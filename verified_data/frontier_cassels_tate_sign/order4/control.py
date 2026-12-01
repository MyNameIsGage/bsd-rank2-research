"""Check the degree-60 scalar independently via translated chords at split primes."""
import json
import os
from pathlib import Path
import shutil
import subprocess

here=Path(__file__).resolve().parent
data=here.parent/"cyclic_fields"
read=lambda p: json.loads(p.read_bytes())
pts=read(data/"2834-points.json")
rhs=read(data/"2834-norm.json")
trans=read(here/"scalar.json")
inputs=dict(first=pts["first"]["field"],second=pts["second"]["field"],quartic=pts["quartic"],
            sigmaA=[pts["generator_denominator"],pts["generator_numerators"]],scalar=[rhs["denominator"],rhs["numerators"]],
            Aco=read(data/"2834-first-chord.json")["jacobian_difference_xy"],Tco=read(data/"2834-cocycle.json")["cocycle_xy"],
            field12=trans["polynomial12"],target=trans["scalar"])
gp=os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
if not gp:
    raise SystemExit("Set BSD_GP to the executable")
src="\n".join(p.read_text(encoding="utf8") for p in (data/"norm.gp",here.parent/"reduced2834/reduce.gp",here/"control.gp"))
src+="\n"+"".join(k+"="+json.dumps(v)+";\n" for k,v in inputs.items())
out=[]
for prime in (240631,331031):
    prog=src+f'iferr(print(checkAt({prime})),e,print(e);quit(1));quit;\n'
    run=subprocess.run([gp,"-fq","-s","200M"],input=prog,text=True,capture_output=True,timeout=75)
    if run.returncode or run.stderr.strip():
        raise SystemExit(run.stdout[-500:]+run.stderr[-500:])
    out.append(json.loads(run.stdout))
print(out)
(here/"controls.json").write_text(json.dumps(dict(columns=["prime","embeddings","distinct","independent chord products",
    "nonfifths counted over 240 embeddings","first [h,a,cstar,cstar^((p-1)/5)]"],rows=out),indent=2)+"\n")
