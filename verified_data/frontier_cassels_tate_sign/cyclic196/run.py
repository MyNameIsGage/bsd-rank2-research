from pathlib import Path
import json
import os
import shutil
import subprocess
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parent / "cyclic_fields"
MODELS = HERE.parent / "models196"
GP = os.environ.get("BSD_GP") or shutil.which("gp") or str(Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe")
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)
LIB = '\n'.join(f'read("{path}");' for path in [
    "../models196/geometry.gp", "../models196/marking.gp", "../cyclic_fields/search.gp",
    "../cyclic_fields/cocycle.gp", "../cyclic_fields/norm.gp", "norm196.gp"])


def gp(code):
    script = LIB + "\niferr(print(" + code + "),e,print(e);quit(1));quit(0)\n"
    start = monotonic()
    r = subprocess.run([GP, "-fq", "-s", "500M"], cwd=HERE, input=script,
                       capture_output=True, text=True, timeout=75)
    if r.returncode or r.stderr.strip():
        raise RuntimeError(r.stdout[-1800:] + r.stderr[-1800:])
    print(f"GP {code.partition('(')[0]} {monotonic()-start:.2f}s", file=sys.stderr)
    return json.loads(r.stdout)


def call(name, *args):
    return gp(name + "(" + ",".join(map(str,args)) + ")")


def load(path):
    return json.loads(path.read_text())


def save(name, data):
    (HERE / name).write_text(json.dumps(data,separators=(",", ":")) + "\n")


def points():
    models = load(MODELS / "fisher.json")["rows"]
    selected = []
    for row in (8, 2):
        candidates = [candidate for path in SEARCH.glob("196794-height-*.json")
                      for rec in load(path) if rec["row"] == row
                      for candidate in rec["small_sections"] if candidate["group"] == 120]
        src = min(candidates,key=lambda v: abs(v["disc"]))
        poly, den, coords = call("pointCertificate", models[row-1], src["h"])
        assert poly == src["reduced"]
        disc, sq, group = gp(f"my(f=Polrev({poly}),d=nfdisc(f));[d,core(d),polgalois(f)[1]]")
        assert disc == src["disc"] and group == 120
        diff = call("difference196", models[row-1], coords, den, poly)
        selected.append(dict(row=row,mark="+V1" if row==8 else "-V2",h=src["h"],quintic=poly,
                             field_disc=disc,disc_squareclass=sq,group=group,point_den=den,point_numerators=coords,difference=diff))
    assert selected[0]["disc_squareclass"] != selected[1]["disc_squareclass"]
    save("points.json",selected)


def compute(step):
    if step == "points":
        return points()
    a, b = load(HERE / "points.json")
    if step == "orbit":
        field, co, abscissas, rev = call("orbit196", a["quintic"], a["difference"])
        return save("orbit.json",dict(field=field,coefficients=co,basis=["1","X","Y","X^2","XY"],abscissa_polynomial=abscissas,reversal=rev))
    o = load(HERE / "orbit.json")
    if step == "den":
        den = call("makeDen", o["field"],o["coefficients"],b["quintic"],b["difference"])
        return save("denominator.json",dict(degree=480,expr="F(T)",element=den))
    den=load(HERE / "denominator.json")["element"]
    if step == "diagonal":
        inv=load(HERE / "inverse.json")["element"]
        a12,s10,e2,d2,target=call("diagonal",o["field"],o["reversal"],b["quintic"],inv)
        tests=call("diagonalControl",a12,s10,e2,d2,target,load(HERE / "controls.json")["controls"])
        return save("diagonal.json",dict(degree=240,trace12=a12,trace10=s10,first_difference_squared=e2,second_difference_squared=d2,expr="c/(v-u)^5",element=target,controls=tests))
    if step == "fifth":
        checks=call("fifth196",a["quintic"],a["difference"],o["field"],o["coefficients"],b["quintic"],b["difference"],den)
        return save("fifth.json",dict(controls=checks))
    if step == "inverse":
        inv = call("inverseDen",o["field"],b["quintic"],den)
        return save("inverse.json",dict(degree=480,expr="1/F(T)",element=inv))
    if step == "controls":
        invpath=HERE / "inverse.json"
        inv=load(invpath)["element"] if invpath.exists() else []
        v=call("controls196",a["quintic"],a["difference"],o["field"],o["coefficients"],b["quintic"],b["difference"],den,inv)
        return save("controls.json",dict(controls=v))
    raise ValueError(step)


if __name__=="__main__":
    compute(sys.argv[1])
