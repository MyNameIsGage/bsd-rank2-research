"""Exact mod-25 and mod-49 horizontal comparison, with admissible local groups."""
import argparse
import json
import os
import subprocess
import sys
from time import monotonic
from run import HERE, MODELS, DEADLINE, pari, store, horizontal

def compute(p,control,gp):
    h=p**2
    model,basis=MODELS[389]
    fixed=([10651,13151] if control else [5351,10651]) if p==5 else []
    args="ellinit("+json.dumps(model)+"),"+json.dumps(basis)+","+str(h)+",389,"+json.dumps(fixed)
    start=monotonic()
    geom=pari("geometry","geometry("+args+")",gp)
    result=horizontal(geom,389,h)
    assert all((r[0]-1)%h==r[1]%h==0 for r in geom["rows"])
    record=dict(q=p,log_modulus=h,geometry=geom,**result,seconds=round(monotonic()-start,3))
    suffix="-control" if control else ""
    store(f"lift-{h}{suffix}.json",record)
    print(h,result["pair"],result["full_symbol_numerator"],result["full_symbol_denominator"],
          result["full_digit"],result["weighted_square"],result["kappa"],flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default=os.environ.get("BSD_GP","gp"))
    parser.add_argument("--worker",type=int,choices=[5,7],help=argparse.SUPPRESS)
    parser.add_argument("--control",action="store_true")
    args=parser.parse_args()
    if args.worker:
        compute(args.worker,args.control,args.gp)
    else:
        for p,control in ((5,False),(5,True),(7,False)):
            command=[sys.executable,"-B",__file__,"--gp",args.gp,"--worker",str(p)]
            subprocess.run(command+(["--control"] if control else []),timeout=DEADLINE,check=True)
