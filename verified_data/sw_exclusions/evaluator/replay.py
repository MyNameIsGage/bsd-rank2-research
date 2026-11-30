"""Run the generalized evaluator on the positive odd-prime regulator rows."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=2)
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--min-prime",type=int,default=3)
    parser.add_argument("--max-prime",type=int,default=49999)
    parser.add_argument("--outdir",type=Path,required=True)
    args=parser.parse_args()
    curves=json.loads((HERE.parent/"curves.json").read_text())
    with (HERE.parent/"scan/regulators.csv").open() as f:
        targets=[(r["curve"],int(r["p"])) for r in csv.DictReader(f)
                 if r["valuation"] and int(r["valuation"])>=1
                 and args.min_prime<=int(r["p"])<=args.max_prime and int(r["p"])>2]
    args.outdir.mkdir(exist_ok=True,parents=True)
    def run(pair):
        name,p=pair
        curve=curves[name]
        command=[sys.executable,"-B",str(HERE/"evaluate.py"),"--model",
                 *map(str,curve["model"]),"--level",str(curve["conductor"]),"--prime",str(p),
                 "--workers",str(args.workers),"--output",str(args.outdir/f"{name}_{p}.json")]
        subprocess.run(command,check=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(run,sorted(targets,key=lambda pair:-pair[1])))
