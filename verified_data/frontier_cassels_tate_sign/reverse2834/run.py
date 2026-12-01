"""Build the reversed norm scalar and verify its fixed-field representation in PARI."""
from pathlib import Path
import os
import json
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "cyclic_fields"
GP = os.environ.get("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp") or str(
    Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe")

def gp(name, args):
    source = (DATA / "norm.gp").read_text() + "\n" + (HERE / "reverse.gp").read_text(encoding="utf-8-sig")
    call = name + "(" + ",".join(map(str,args)) + ")"
    code = source + "\ndefault(realprecision,200);iferr(print(" + call + "),e,print(e);quit(1));quit(0)\n"
    out = subprocess.run([GP,"-fq","-s","300M"], input=code, text=True, capture_output=True, timeout=70)
    if out.returncode or out.stderr.strip():
        raise RuntimeError((out.stdout[-400:],out.stderr[-1000:]))
    return json.loads(out.stdout)

def load(name):
    return json.loads((DATA / ("2834-" + name + ".json")).read_text())

def write(name, obj):
    (HERE / (name + ".json")).write_text(json.dumps(obj,separators=(",",":")) + "\n")

if __name__ == "__main__":
    points, old, second = (load(s) for s in ("points","cocycle","first-chord"))
    k, fa, fu = points["quartic"], points["second"]["field"], second["quintic"]
    aut = [points["generator_denominator"],points["generator_numerators"]]
    args = [k,fa,fu,old["jacobian_orbit_function"],second["jacobian_difference_xy"],old["cocycle_xy"],aut]
    mirror, packed, F = gp("reverseTower", args)
    write("tower", dict(quartic=k, first_quintic=fa, second_quintic=fu,
                        quartic_involution=mirror, first_orbit_function=F, c=packed[0],c0=packed[1],
                        theta=packed[2],theta_formula="b*u+mirror(b)*v", basis="b^i*u^j*v^k, i+4*j+20*k"))
    print("exact signed orbit, scalar, involution and reconstruction", flush=True)
    P, Q = gp("absolute40",[k,fu,packed[2],packed[1]])
    write("absolute",dict(degree=40,polynomial=P,scalar_denominator=Q[0],numerator_polynomial=Q[1],
                          scalar_representation="Q(theta)/(D*Pprime(theta))",relative_norm_polynomial=fa))
    print("exact degree 40 polynomial and scalar",flush=True)
    checks=[gp("finiteRev",[*args,packed,p]) for p in [10529,39439,47869]]
    assert all(row[1:3]==[80,160] for row in checks)
    write("controls",dict(columns=["prime","embeddings","translated chord evaluations","distinct reduced theta values","sample (b,u,v,T,c0,[(Z,c)])"],checks=checks))
    print("finite controls",[(x[:4]) for x in checks])
