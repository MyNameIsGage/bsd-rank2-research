"""Certified direct Kurihara sum using the visibility partner's own newform."""
import argparse
from fractions import Fraction
from itertools import combinations
import hashlib
import json
from math import ceil
from pathlib import Path
import os
import subprocess
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
CACHE=HERE/"cache"
sys.path.insert(0,str(HERE.parent/"rank1"))
import triple
from traces import LIMIT,STEP

def controls(gp):
    result=subprocess.run([gp,"-fq","-s","250M",str(HERE/"controls.gp")],capture_output=True,
                          text=True,check=True,timeout=70)
    if result.stderr or result.stdout.splitlines()[-1]!="PASS":
        raise RuntimeError(result.stderr+result.stdout)
    receipt={}
    for line in result.stdout.splitlines()[:-1]:
        k,v=line.split(" ",1)
        receipt[k]=v if k=="period" else json.loads(v)
    return receipt

def recognize(value, error, omega):
    # The curve is optimal and its modular degree is 172800 at cube-free level.
    # Use the full degree as a denominator bound without assuming Manin constant one.
    M=172800
    ends=[M*(value+sgn*2*error)/per for sgn in (-1,1) for per in omega]
    lo,hi=min(ends),max(ends)
    num=ceil(lo)
    assert num==hi.numerator//hi.denominator and num%M==0
    return num//M,(hi-lo)/M

def prepare():
    runs=json.loads((HERE/"traces.json").read_bytes())
    an=np.memmap(CACHE/"coefficients.i32",dtype="<i4",mode="w+",shape=(LIMIT+1,))
    assert len(runs)==(LIMIT+STEP-1)//STEP
    for start,r in zip(range(0,LIMIT,STEP),runs):
        stop=min(start+STEP,LIMIT)
        assert start==r["start_exclusive"] and stop==r["stop"]
        raw=(CACHE/f"ap-{start}.bin").read_bytes()
        assert hashlib.sha256(raw).hexdigest()==r["sha256"]
        triple.coefficients(an,start,stop,np.frombuffer(raw,dtype="<i2"))
    return an

def main(gp):
    data=controls(gp)
    (HERE/"controls.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf8")
    N,delta,tam,T,sign,rank=data["model"]
    assert (N,tam,T,sign,rank)==(196794,8,1,-1,[3,3]) and delta<0
    curve=dict(a=[1,-1,0,234,256],delta=delta,roots=[(Fraction(-2),Fraction(-1))])
    per=triple.period(curve,triple.pi_ball())
    omega=(Fraction(per.lo,2*triple.S),Fraction(per.hi,2*triple.S))
    triple.recognize=recognize
    an=prepare()
    assert list(an[1:1001])==data["prefix"]
    rows=[]
    for k in (1,2,3):
        for support in combinations((11,31,131),k):
            row=triple.mixed(an,support,omega)
            # mixed() supplies both real-period digits for the two-component donor.
            # F has one real component.
            row["component_digit_mod5"]=row["full_digit_mod5"]
            if len(support)==1:
                assert row["signed_full_integer"]==data[f"singleton{support[0]}"]
            rows.append(row)
            print(support,row["signed_full_integer"],row["full_digit_mod5"],flush=True)
            out=dict(model=curve["a"],full_real_period=per.decimal_bounds(35),denominator_lattice=172800,
                     weighted_determinant=data["D"],localization_determinant=data["det"],rows=rows)
            (HERE/"result.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default=os.environ.get("BSD_GP","gp"))
    options=parser.parse_args()
    main(options.gp)
