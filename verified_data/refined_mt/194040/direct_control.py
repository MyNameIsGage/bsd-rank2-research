"""Check each small-denominator symbol by a separate rational Fourier enclosure."""
import argparse
from fractions import Fraction as F
import json
from math import ceil,floor,factorial
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
DATA=HERE.parents[1]
sys.path.insert(0,str(DATA/"ota_audit"))
from benchmark_moments import (SCALE,PI_LOW,PI_HIGH,cos_error_units,cos_scaled,
                                exp_neg_partial,sqrt_interval,verify_pi)
N=194040
MODEL=[0,0,0,-456382227,-3752677112114]


def run(gp):
    verify_pi()
    omega=[F(x)/2 for x in json.loads((DATA/"nontrivial_sha/intervals/194040.cu1.json")
                                  .read_bytes())["194040.cu1"]["full_period"]]
    expected=json.loads((HERE/"bins.json").read_bytes())["control_twice_symbols"]
    K=1600*max(map(int,expected))
    inp=f"E=ellinit({MODEL});print(ellan(E,{K}))\nquit\n"
    a=[0,*json.loads(subprocess.check_output([gp,"-fq"],input=inp,text=True))]
    assert len(a)==K+1 and sum(F(20**j,factorial(j)) for j in range(70))>480000000
    sqrt_lo,sqrt_hi=sqrt_interval(F(N))
    worst=F(0)
    for r0,values in expected.items():
        r=int(r0)
        lo,hi=2*PI_LOW/(r*sqrt_hi),2*PI_HIGH/(r*sqrt_lo)
        L=1600*r
        assert lo*L>20
        zl,zu=exp_neg_partial(hi,25),exp_neg_partial(lo,26)
        z=int(zl*SCALE)
        assert 0<zl<=zu<1 and zu*SCALE<=z+2
        d=SCALE
        bins=[0]*r
        for n in range(1,L+1):
            d=d*z//SCALE
            bins[n%r]+=d*a[n]//n
        cosine=[cos_scaled(j,r) for j in range(r)]
        err=2*(2/(480000000*(1-zu))+F(3*L*(L+1)+L,SCALE)
               +cos_error_units()*sum(abs(b) for b in bins)/SCALE**2)
        for j in range(1,r):
            b=pow(N*j,-1,r)
            v=F(sum(vv*(cosine[j*i%r]+cosine[b*i%r]) for i,vv in enumerate(bins)),SCALE**2)
            low=min((v-err)/o for o in omega)
            high=max((v+err)/o for o in omega)
            assert ceil(low)==floor(high) and values[j-1]==2*ceil(low)
            worst=max(worst,high-low)
    return {"checked":sum(map(len,expected.values())),"denominators":list(map(int,expected)),
            "max_normalized_interval_width_nanounits":ceil(worst*10**9)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gp",default="gp")
    a=p.parse_args()
    res=run(a.gp)
    (HERE/"direct_control.json").write_text(json.dumps(res,indent=2)+"\n",encoding="ascii")
