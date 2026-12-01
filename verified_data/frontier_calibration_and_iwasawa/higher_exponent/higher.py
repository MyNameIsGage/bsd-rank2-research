"""Exact interval evaluation for the exponent-25 control (standard library plus GP)."""
import argparse
from fractions import Fraction as F
import json
from math import ceil, gcd, prod
from pathlib import Path
import subprocess
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"nontrivial_sha/intervals"))
from certify import exact, pi_ball, period, S

N = 423801
MODEL = [0,0,1,-17034726259173,-27061436852750306309]
SCALE = 10**30
M = 837
GP = r"""
foldcurve(n,L,z,S)={
  my(E=ellinit([0,0,1,-17034726259173,-27061436852750306309]),a=Vecsmall(ellan(E,L)),w=S,b=vector(n));
  for(k=1,L,w=(w*z)\S;b[k%n+1]+=(a[k]*w)\k);print(b)
};
"""

def real_cosines(n):
    pi=pi_ball()
    cosines=[]
    for k in range(n):
        x=pi.scale(2*min(k,n-k),n)
        xx=x*x
        t=exact(1);v=t
        for j in range(1,46):
            t=(t*xx).scale(-1,(2*j)*(2*j-1))
            v=v+t
        v=v.pad(exact(F(4**92, __import__("math").factorial(92))).hi)
        cosines.append((v.lo+v.hi)*SCALE//(2*S))
        assert v.hi-v.lo < S//SCALE
    return cosines


def symbols(gp,primes,period_interval):
    n=prod(primes)
    h=pi_ball().scale(2,651*n)
    z=exact(-1)*h
    z=z.trans("exp")
    scaled=z.lo*SCALE//S
    assert scaled==z.hi*SCALE//S
    last=ceil(F(45*S,h.lo))
    assert last <= 2200000
    code=GP+f"\nfoldcurve({n},{last},{scaled},{SCALE});quit;\n"
    start=monotonic()
    run=subprocess.run([gp,"-fq","-s","400M"],input=code,capture_output=True,text=True,check=True,timeout=75)
    if run.stderr:raise RuntimeError(run.stderr)
    bins=json.loads(run.stdout)
    seconds=monotonic()-start
    cosines=real_cosines(n)
    weights=[sum(v*cosines[a*k%n] for k,v in enumerate(bins)) for a in range(n)]
    # Analytic tail <= 2/(h)*exp(-45), roundoff <= 4(L+1)^2/SCALE,
    # quantization of exact interval cosines <= 2/SCALE per coefficient.
    radius=F(1,10**12)
    assert F(2*651*n,6*3*10**19)+F(4*(last+1)**2+4*last,SCALE)<radius
    logs={p:{pow(g,j,p):j%5 for j in range(p-1)} for p,g in ((11,2),(41,6)) if p in primes}
    grid=[0]*(5**len(primes))
    counts=[0]*len(grid)
    if not primes:
        val=F(2*weights[0],SCALE**2)
        ends=[M*(val+x*2*radius)/o for x in (-1,1) for o in period_interval]
        numerator=ceil(min(ends));assert numerator == max(ends)//1 and numerator%M==0
        grid[0]=numerator//M
    else:
        for a in range(1,(n+1)//2):
            if gcd(a,n)>1:continue
            b=-pow(N*a,-1,n)%n
            v=2*F(weights[a]+weights[b],SCALE**2)
            ends=[M*(v+x*4*radius)/o for x in (-1,1) for o in period_interval]
            numerator=ceil(min(ends))
            assert numerator == max(ends)//1 and numerator%M==0
            j=0
            for p in primes:j=5*j+logs[p][a%p]
            counts[j]+=1
            grid[j]+=numerator//M
        assert len(set(counts))==1 and 2*sum(counts)==prod(p-1 for p in primes)
    mixed=0
    for j,v in enumerate(grid):
        digits=[j//(5**k)%5 for k in range(len(primes))]
        mixed+=v*prod(digits)
    return dict(primes=list(primes),n=n,terms=last,integer_bins=grid,signed_integer=mixed,
                residue=mixed%5,seconds=round(seconds,3),gp_timeout=75)


def main(gp):
    curve=dict(a=MODEL,delta=-29899138071502687532752117055187,roots=[(F(4765812),F(4765813))])
    per=period(curve,pi_ball())
    rows=[symbols(gp,I,(F(per.lo,S),F(per.hi,S))) for I in [(),(11,),(41,),(11,41)]]
    value=rows[-1]["residue"]
    bproduct=1*2
    square_class_representative=value*pow(bproduct,-1,5)%5
    report=dict(curve="423801.ci1",model=MODEL,full_period=per.decimal_bounds(40),rows=rows,
                weights=[1,2],reference_free_representative=square_class_representative,
                legendre=pow(square_class_representative,2,5),candidate_full_unit=16%5)
    (HERE/"check.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    print([(r["n"],r["signed_integer"],r["residue"]) for r in rows],square_class_representative)


if __name__=="__main__":
    arg=argparse.ArgumentParser(description=__doc__);arg.add_argument("gp");main(arg.parse_args().gp)
