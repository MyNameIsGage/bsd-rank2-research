"""Decode public numeric rows and run the registered GP model-identification probe."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
parser = argparse.ArgumentParser()
parser.add_argument("primes", type=int, nargs="+")
parser.add_argument("--first", type=int, default=12)
parser.add_argument("--curve", choices=("196794", "2834"), default="196794")
parser.add_argument("--gp", default=os.environ.get("BSD_GP") or shutil.which("gp"))
args = parser.parse_args()
if not args.gp:
    parser.error("supply --gp or BSD_GP")
if args.curve == "196794":
    filename = "fisher.json"
    E, F = [1,-1,0,-672055191,-6705708066275], [1,-1,0,234,256]
    points = [[2,26],[-1,5],[29,161]]
else:
    filename = "fisher2834.json"
    E, F = [1,-1,1,-8109,-279017], [1,0,0,-607,5721]
    points = [[-10,109],[-28,45]]
rows = json.loads((HERE / filename).read_bytes())["rows"][:args.first]
assert all(len(row)==50 and all(type(u) is int for u in row) for row in rows)
program = (HERE / "geometry.gp").read_text(encoding="utf8") + "\n"
program += (ROOT / "verified_data/frontier_calibration_and_iwasawa/calibration/weights.gp").read_text(encoding="utf8").replace("weight(","libraryweight(") + "\n"
for key, val in {"modelE":E,"modelF":F,"points":points,"places":args.primes,"data":rows}.items():
    program += key + "=" + json.dumps(val) + ";\n"
program += 'setrand(4173);\n' + (HERE / "identify.gp").read_text(encoding="utf8") + '\n'
p = subprocess.run([args.gp, "-fq", "-s", "128M"], input=program, cwd=HERE, timeout=75,
                   text=True, capture_output=True)
if p.returncode or p.stderr.strip() or not p.stdout.rstrip().endswith("PASS"):
    raise SystemExit(p.stdout+p.stderr)
print(p.stdout,end="")
