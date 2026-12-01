"""Run split-prime or characteristic-zero orientation checks for Fisher's model rows."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

here=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("curve", choices=["2834","196794"])
parser.add_argument("primes", nargs="*", type=int)
parser.add_argument("--seed",type=int,default=44113)
parser.add_argument("--global-check",action="store_true")
parser.add_argument("--cocycle",action="store_true",help="calculate signed differences on the ordered pairs and triples of a degree-five orbit")
parser.add_argument("--example67",action="store_true",help="use Fisher's separately printed 2834 model")
parser.add_argument("--first-row",type=int,default=1)
parser.add_argument("--last-row",type=int,default=12)
parser.add_argument("--section",type=int,nargs=5,default=[],help="fixed hyperplane for characteristic-zero checks")
parser.add_argument("--gp",default=os.getenv("BSD_GP") or shutil.which("gp"))
args=parser.parse_args()
if not args.gp:
    parser.error("supply --gp or set BSD_GP")
if not (args.global_check or args.cocycle or args.primes):
    parser.error("supply split primes, --global-check or --cocycle")
if args.global_check and args.cocycle:
    parser.error("select one characteristic-zero check per run")
short=args.curve=="2834"
E=[1,-1,1,-8109,-279017] if short else [1,-1,0,-672055191,-6705708066275]
F=[1,0,0,-607,5721] if short else [1,-1,0,234,256]
points=[[-10,109],[-28,45]] if short else [[2,26],[-1,5],[29,161]]
vectors=([[0,2],[0,1],[2,0],[2,2],[2,4],[2,1],[2,3],[1,0],[1,3],[1,1],[1,4],[1,2]]
         if short else [[0,2],[0,1],[2,0],[2,3],[2,1],[2,4],[2,2],[1,0],[1,2],[1,4],[1,1],[1,3]])
rows=json.loads((here/("fisher2834.json" if short else "fisher.json")).read_bytes())["rows"]
if args.example67:
    if not short:
        parser.error("Example 6.7 is on 2834")
    rows=[[0,-1,1,0,0, 1,0,0,0,-1, 0,1,0,0,-2, 0,1,0,-1,-1,
           -1,1,1,0,2, 0,-1,0,1,1, -1,-1,0,0,0, -1,1,0,1,0,
           0,0,1,1,0, 1,0,0,0,0]]
    vectors=[[2,0]]
else:
    if not 1 <= args.first_row <= args.last_row <= 12:
        parser.error("row numbers must lie between 1 and 12 in increasing order")
    rows=rows[args.first_row-1:args.last_row]
    vectors=vectors[args.first_row-1:args.last_row]
program=(here/"geometry.gp").read_text(encoding="utf8")+"\n"+(here/"marking.gp").read_text(encoding="utf8")+"\n"
for line in (here.parent/"pairing"/("map-"+args.curve+".txt")).read_text().splitlines():
    if line.startswith(("x_E(phi(T)) = ","Y_E(phi(T))/Y_F(T) = ")):
        poly=line.split(" = ",1)[1]
        if not re.fullmatch(r"[y0-9+\-/*^ ]+",poly):
            raise ValueError("expected an arithmetic polynomial in y")
        program+=("xMap" if line.startswith("x_E") else "yMap")+"="+poly+";\n"
for name,value in {"data":rows,"modelF":F,"modelE":E,"points":points,"vs":vectors,"places":args.primes,"seed":args.seed,"offset":args.first_row-1,"fixedH":args.section}.items():
    program+=name+"="+json.dumps(value)+";\n"
if args.global_check or args.cocycle:
    program+=(here/"closed.gp").read_text(encoding="utf8")+"\n"
    program+=(here/("cocycle.gp" if args.cocycle else "global.gp")).read_text(encoding="utf8")+"\n"
else:
    program+='setrand(seed);iferr(for(i=1,#places,print("signs ",signedRows(data,vs,places[i])));print("PASS"),err,print(err);quit(1));quit;\n'
p=subprocess.run([args.gp,"-fq","-s","128M"],input=program,cwd=here,capture_output=True,text=True,timeout=75)
if p.returncode or p.stderr.strip() or not p.stdout.rstrip().endswith("PASS"):
    raise SystemExit(p.stdout+p.stderr)
print(p.stdout,end="")
