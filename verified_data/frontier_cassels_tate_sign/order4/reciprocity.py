"""Verify signed norm reciprocity in the glued field and on the rank-one models."""
import json
import os
from pathlib import Path
import shutil
import subprocess

here = Path(__file__).resolve().parent
base = here.parent

def read(path):
    return json.loads((base / path).read_bytes())

fields = read("cyclic_fields/2834-points.json")
orbit = read("cyclic_fields/2834-first-orbit.json")
c = read("cyclic_fields/2834-norm.json")
reverse = read("reverse2834/tower.json")
target = read("order4/support.json")
other_norm = read("reverse2834/field-check.json")
rows = {row["row"]: row for row in read("cyclic196/points.json")}
parameters = dict(first=fields["first"]["field"], second=fields["second"]["field"],
                  f24=orbit["field"], sqrtD=orbit["sqrt13"], scalar=[c["denominator"],c["numerators"]],
                  AX=read("cyclic_fields/2834-first-chord.json")["jacobian_difference_xy"],
                  FY=reverse["first_orbit_function"], f8=rows[8]["quintic"], f2=rows[2]["quintic"],
                  e8=rows[8]["difference"], e2=rows[2]["difference"],
                  absforward=target["norm"], rnum=other_norm["norm_numerator_factors"],
                  rden=other_norm["norm_denominator_factors"], rsign=other_norm["norm_sign"])
gp = os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
if not gp:
    raise SystemExit("Set BSD_GP to the GP executable")
program = "\n".join((base / path).read_text(encoding="utf8") for path in
                    ("cyclic_fields/norm.gp", "reduced2834/reduce.gp", "order4/reciprocity.gp"))
program += "\n" + "".join(k+"="+json.dumps(v)+";\n" for k,v in parameters.items())

def evaluate(expr, timeout=75):
    run = subprocess.run([gp,"-fq","-s","450M"], input=program +
                         f"iferr(print({expr}),e,print(e);quit(1));quit;\n",
                         text=True, capture_output=True, timeout=timeout)
    if run.stderr.strip() or run.returncode:
        raise SystemExit(run.stderr[-1200:] + run.stdout[-300:])
    return json.loads(run.stdout)

norm48 = evaluate("exactRec()")
others = [evaluate(f"other({p})") for p in (34033,229799,373453)]
ratio, common, factors = evaluate("absoluteCompare()", 65)
result = dict(common_norm_in_degree48=norm48, rank_one_columns=["p","norm residues for all 4 by 4 cycle steps"],
              rank_one_controls=others, rational_norm_quotient_60th_root=ratio,
              common_denominator_factor=common, bounded_factors=factors)
(here / "reciprocity.json").write_text(json.dumps(result,separators=(",",":"))+"\n", encoding="utf8")
print("degree 48 identity, rank-one controls", [(p,len(a)) for p,a in others], "60th root",ratio,
      "cofactor splits",len(factors))
