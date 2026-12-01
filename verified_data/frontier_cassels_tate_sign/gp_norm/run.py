"""Run the PARI relative norm attempt with its fixed time and memory bounds."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

here = Path(__file__).resolve().parent
source = here.parent / "cyclic_fields"

def read(name):
    return json.loads((source / name).read_bytes())

orbit = read("2834-first-orbit.json")
points = read("2834-points.json")
scalar = read("2834-norm.json")
data = dict(f24=orbit["field"], sqrtD=orbit["sqrt13"], f5=points["second"]["field"],
            fx=points["first"]["field"], rhs=[scalar["denominator"], scalar["numerators"]])
if sys.argv[1:] == ["--reduced"]:
    reduced = json.loads((here.parent / "reduced2834/absolute.json").read_bytes())
    data = dict(fld=reduced["polynomial"], rel=reduced["relative_norm_polynomial"],
                num=reduced["numerator_polynomial"], den=reduced["scalar_denominator"])
    script = "reduced.gp"
elif not sys.argv[1:]:
    script = "solver.gp"
else:
    sys.exit("usage: run.py [--reduced]")
program = "".join(key + "=" + json.dumps(val) + ";\n" for key, val in data.items())
program += (here / script).read_text(encoding="utf8")
gp = os.environ.get("BSD_GP") or shutil.which("gp")
if not gp:
    sys.exit("Set BSD_GP to the executable")
try:
    stack = os.environ.get("BSD_GP_NORM_STACK", "256M")
    p = subprocess.run([gp, "-fq", "-s", stack], input=program.encode(), capture_output=True, timeout=70)
except subprocess.TimeoutExpired as e:
    print((e.stdout or b"").decode().rstrip())
    print("TIMEOUT at 70 seconds")
    sys.exit(2)
print(p.stdout.decode().rstrip())
if p.stderr:
    print(p.stderr.decode().rstrip())
sys.exit(p.returncode or int(bool(p.stderr) or not p.stdout.rstrip().endswith(b"PASS")))
