"""Compare shipped grids with the audited revision. Run with BSD_GP or gp on PATH."""
import json
from math import isqrt
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
TOOL = ROOT/"tools/hecke_row"
sys.path.insert(0, str(TOOL))
from fricke import evaluate_grid, period_interval
from pari import Pari, require

gp = Pari(timeout=30)
base = "787cae4"
cases = sorted((TOOL/"certificates").glob("*.json"))
require(len(cases)==34, "certificate count")
changed, counts = [], {}
for path in cases:
    old = json.loads(subprocess.check_output(
        ["git","show",f"{base}:{path.relative_to(ROOT).as_posix()}"], cwd=ROOT))
    new = json.loads(path.read_bytes())
    if old.get("symbols",{}).get("method")=="fricke":
        before = old["symbols"].pop("omega_interval")
        after = new["symbols"].pop("omega_interval")
        if before != after:
            changed.append(path.name)
        require(old==new, path.name)
        curve, symbols = new["curve"], new["symbols"]
        n, p = curve["conductor"], new["request"]["p"]
        limit = symbols["coefficients_used"]
        line, = gp.run(f'print(ellan(ellinit({curve["model"]}),{limit}));')
        an = [0]+json.loads(line)
        m, count = 1, 0
        while True:
            args = m,n,curve["root_number"],an,symbols["grid"]
            a,_ = evaluate_grid(*args,before)
            b,_ = evaluate_grid(*args,after)
            require(a==b, (path.name,m))
            count += sum(x is not None for x in a)
            cutoff = 4*m*(isqrt(n)+1)
            require(cutoff<=limit, "unexpected cutoff")
            if cutoff==limit:
                break
            m *= p
        counts[path.name] = count
    require(old==new, path.name)
require(len(counts)==21, "Fricke count")

# Additional stress test of cancellation in the second AGM input.
tested = squarefree = 0
for a3 in (0,1):
    rows = gp.run(f"""default(realprecision,120);
for(a=-20,20,for(b=-20,20,E=ellinit([0,0,{a3},a,b]);if(#E,print([a,b,E.disc,floor(E.omega[1]*2^104),ceil(E.omega[1]*2^104),issquarefree(ellglobalred(E)[1])]))));""")
    for row in rows:
        a,b,disc,l,h,sq = json.loads(row)
        model = [0,0,a3,a,b]
        lo,hi = period_interval(dict(model=model,discriminant=disc))
        require(lo<=l<=h<=hi, model)
        tested += 1
        squarefree += sq
print(json.dumps(dict(base=base, certificates=len(cases), omega_interval_changes=changed,
                      identical_grid_values=counts, total_grid_values=sum(counts.values()),
                      enclosed_models=tested, squarefree_conductors=squarefree),indent=2))
