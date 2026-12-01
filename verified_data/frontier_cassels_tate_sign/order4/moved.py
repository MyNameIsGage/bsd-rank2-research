"""Check the two moved-divisor evaluation corrections on both signed pairs."""
import json
import os
from pathlib import Path
import shutil
import subprocess

here = Path(__file__).resolve().parent
base = here.parent

def read(path):
    return json.loads((base / path).read_bytes())

points = read("cyclic_fields/2834-points.json")
rows = {row["row"]: row for row in read("cyclic196/points.json")}
cases = {
    2834: (dict(model=[1,-1,1,-8109,-279017], fx=points["first"]["field"],
                fy=points["second"]["field"], ax=read("cyclic_fields/2834-first-chord.json")["jacobian_difference_xy"],
                by=read("cyclic_fields/2834-cocycle.json")["cocycle_xy"],
                act=[points["generator_denominator"], points["generator_numerators"]]), (10529,39439,47869)),
    196794: (dict(model=[1,-1,0,-672055191,-6705708066275], fx=rows[8]["quintic"],
                  fy=rows[2]["quintic"], ax=rows[8]["difference"], by=rows[2]["difference"]), (34033,229799,373453))
}
gp = os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
if not gp:
    raise SystemExit("Set BSD_GP to the GP executable")
src = "\n".join((base / p).read_text(encoding="utf8") for p in
                ("reduced2834/reduce.gp", "order4/reciprocity.gp", "order4/moved.gp"))
out = {}
for curve, (parameters, primes) in cases.items():
    prog = src + "\n" + "".join(k+"="+json.dumps(v)+";\n" for k,v in parameters.items())
    out[curve] = []
    for p in primes:
        cmd = prog + f"mode=1;iferr(print(testMoved({curve},{p})),e,print(e);quit(1));quit;\n"
        res = subprocess.run([gp,"-fq"],input=cmd,text=True,capture_output=True,timeout=70)
        if res.returncode or res.stderr.strip():
            raise SystemExit(res.stderr[-1000:] + res.stdout[-500:])
        out[curve].append(json.loads(res.stdout))
result = dict(columns=["p", "two divisors [k,h,[first F-evaluation,first G-evaluation,w00]]"],
              tests_per_divisor=10, curves=out)
parameters, primes=cases[2834]
program=src+"\n"+"".join(k+"="+json.dumps(v)+";\n" for k,v in parameters.items())
phase=[]
for p in primes:
    r=subprocess.run([gp,"-fq"],input=program+
                     f"mode=2;iferr(print(testMoved(2834,{p})),e,print(e);quit(1));quit;\n",
                     text=True,capture_output=True,timeout=70)
    if r.returncode or r.stderr.strip():
        raise SystemExit(r.stderr[-1000:]+r.stdout[-500:])
    phase.append(json.loads(r.stdout))
result.update(total_phase_columns=["p","target","conjugate target","norm of central-edge product",
                                  "norm of z+xi","norm of z-xi"],total_phase_recoveries=phase)
(here / "moved.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
print("verified moved-divisor evaluations",sum(len(r)*20 for r in out.values()))
