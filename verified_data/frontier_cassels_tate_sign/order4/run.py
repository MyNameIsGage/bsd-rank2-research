"""Build the order-four transfer scalar on 2834d1. All arithmetic runs in GP."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "cyclic_fields"
def read(name):
    return json.loads((SOURCE / name).read_bytes())

pts = read("2834-points.json")
orbit = read("2834-first-orbit.json")
rhs = read("2834-norm.json")
data = dict(f24=orbit["field"], sqrtD=orbit["sqrt13"], Fco=orbit["curve_function_coefficients"],
            sigmaA=[pts["generator_denominator"],pts["generator_numerators"]], second=pts["second"]["field"],
            first=pts["first"]["field"], quartic=pts["quartic"], scalar=[rhs["denominator"],rhs["numerators"]],
            Tco=read("2834-cocycle.json")["cocycle_xy"])
gp = os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
if not gp:
    sys.exit("Set BSD_GP to a PARI/GP executable")
src = "\n".join(p.read_text(encoding="utf8") for p in
                (SOURCE/"norm.gp", HERE.parent/"reduced2834/reduce.gp", HERE/"compute.gp"))
def call(expr):
    program = src + "\n" + "".join(k+"="+json.dumps(v)+";\n" for k,v in data.items())
    program += "\niferr(print("+expr+"),err,print(err);quit(1));quit;\n"
    res = subprocess.run([gp,"-fq","-s","450M"],input=program,text=True,capture_output=True,timeout=75)
    if res.returncode or res.stderr.strip():
        raise RuntimeError(res.stderr[-500:]+res.stdout[-500:])
    return json.loads(res.stdout)

data["steps"]=call("firstSteps(first)")
out=call("build()")
result=dict(polynomial12=out[0],generator_in_48=out[1],scalar=out[2],source_steps=out[3],
            second_steps=out[4],transfer_coefficient=out[5],polynomial5=data["second"],
            relative_source_polynomial=data["first"],basis="sum of a^i times packed polynomial in h, h=sum_j alpha^j(w*b)")
(HERE/"scalar.json").write_text(json.dumps(result,separators=(",",":"))+"\n",encoding="utf8")
print("exact scalar in degrees 12 x 5; coefficient",out[5])
