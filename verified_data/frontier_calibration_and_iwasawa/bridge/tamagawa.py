"""Test calibration through a Tamagawa divisor using 25-admissible support."""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from time import monotonic
from run import HERE, DEADLINE, horizontal, pari, store

MODEL = [1,0,0,-27,94]
BASIS = [[9,20],[23,97]]

def compute(mode,gp):
    h=5 if mode=="control" else 25
    pair=[71,311] if mode=="control" else []
    if mode=="vertical":
        # At the rank-two Tamagawa divisor one needs two extra regulator digits.
        args="ellinit("+json.dumps(MODEL)+"),"+json.dumps(BASIS)+",5,6,5"
        values=pari("vertical","vertical("+args+")",gp)
        R=values["height"][0][1]
        assert values["height"][0]==values["height"][1] and values["height"][0][0]==2 and R%25==0
        alpha=values["ordinary"][1]
        eps=(1-pow(alpha,-1,125))**2%125
        c2=values["depth6"][1][2]
        assert c2%25==0
        scaled=(c2//25)*pow(eps*(R//25),-1,125)%125
        store("tam-vertical.json",dict(vertical=values,q=5,c2_mod_3125=c2,
              regulator_mod_3125=R,epsilon_mod_125=eps,normalized_quotient_mod_125=scaled))
        print("vertical",c2,R,eps,scaled)
        return
    if mode=="holdout":
        receipt=json.loads((Path(__file__).resolve().parent/"tam-first.json").read_bytes())
        l,m=receipt["pair"]
        # Fix the next two places strictly above the 25-admissible basis pair.
        source=(Path(__file__).resolve().parent/"geometry.gp").read_text(encoding="utf8").replace(
            "forprimestep(l=1,250000,2*p",f"forprimestep(l={m+50},250000,2*p")
        # Both m and the next start are 1 mod 50 since m is 25-admissible and odd.
        assert (m-1)%50==0
    else:
        source=None
    args="ellinit("+json.dumps(MODEL)+"),"+json.dumps(BASIS)+","+str(h)+",1141,"+json.dumps(pair)
    start=monotonic()
    geom=pari("geometry","geometry("+args+")",gp,source=source)
    result=horizontal(geom,1141,h)
    assert geom["invariants"][:3]==[-2739541,5,1]
    assert all((r[0]-1)%h==r[1]%h==0 for r in geom["rows"])
    store(f"tam-{mode}.json",dict(log_modulus=h,geometry=geom,**result,seconds=round(monotonic()-start,3)))
    print(mode,result["pair"],result["full_symbol_numerator"],result["full_symbol_denominator"],
          result["full_digit"],result["weighted_square"],result["kappa"])

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default=os.environ.get("BSD_GP","gp"))
    parser.add_argument("--worker",choices=["control","first","holdout","vertical"],help=argparse.SUPPRESS)
    args=parser.parse_args()
    if args.worker: compute(args.worker,args.gp)
    else:
        for mode in ("control","first","holdout","vertical"):
            subprocess.run([sys.executable,"-B",__file__,"--worker",mode,"--gp",args.gp],timeout=DEADLINE,check=True)
