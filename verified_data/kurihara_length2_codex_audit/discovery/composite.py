"""Certify the doubled real modular symbols at a squarefree composite conductor.

Use the audited interval and period routines for 53295337.a1. The two discrete
logs are attached to the two prime factors separately. No cyclic primitive
root modulo their product is assumed.
"""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "ota_audit"))
import benchmark_moments as bounds

KERNEL = r"""
foldcoeffs(l,m,L,z,S)={
  my(E=ellinit([1,-1,0,94,9]),n=l*m,A=Vecsmall(ellan(E,L)),pow=S,v=vector(n));
  if(gcd(n,53295337)!=1 || ellrootno(E)!=1, error("Fricke hypothesis"));
  for(k=1,L, pow=(pow*z)\S; v[1+k%n]+=(pow*A[k])\k);
  print([lift(znprimroot(l)),lift(znprimroot(m)),v]);
};
"""

def logs(p, generator):
    v = {}
    a = 1
    for exponent in range(p - 1):
        v[a] = exponent % 3
        a = a * generator % p
    assert a == 1 and len(v) == p - 1
    return v

def probe(gp, left, right):
    n = left*right
    last, z, tail = bounds.numerical_parameters(n)
    cmd = KERNEL + f"\niferr(foldcoeffs({left},{right},{last},{z},{bounds.SCALE}),e,print(e);quit(1));\n"
    run = subprocess.run([gp, "-fq", "-s", "800M", "--default", "parisizemax=2000M"],
                         input=cmd, capture_output=True, text=True, timeout=68)
    if run.returncode or "***" in run.stderr:
        raise RuntimeError(run.stderr + run.stdout[:200])
    g, h, sums = json.loads(run.stdout)
    assert len(sums) == n
    ll, rr = logs(left, g), logs(right, h)
    scale = bounds.SCALE
    cos = [bounds.cos_scaled(j,n) for j in range(n)]
    error = 4*(tail + bounds.cos_error_units()*sum(map(abs,sums))/scale**2)
    lo, hi = bounds.period_interval()
    real = [sum(a*cos[u*k % n] for k,a in enumerate(sums)) for u in range(n//2+1)]
    bins = [[0]*3 for _ in range(3)]
    width, count = Fraction(0), 0
    for a in range(1,n//2+1):
        if math.gcd(a,n)!=1:
            continue
        b = -pow(bounds.N*a,-1,n) % n
        center = Fraction(2*(real[a]+real[min(b,n-b)]),scale**2)
        low = min((center-error)/lo,(center-error)/hi)
        high = max((center+error)/lo,(center+error)/hi)
        integer = math.ceil(low)
        if integer != math.floor(high):
            raise ArithmeticError(f"nonunique interval at {a}/{n}")
        width = max(width,high-low)
        bins[ll[a%left]][rr[a%right]] += integer
        count += 1
    assert 2*count==(left-1)*(right-1)
    mixed = sum(i*j*bins[i][j] for i in range(3) for j in range(3))
    return dict(curve="53295337.a1", q=3, primes=[left,right], generators=[g,h], conductor=n,
                sign_pairs=count, terms=last, max_normalized_interval_width_upper=math.ceil(width*10**6)/10**6,
                integer_bins=bins, mixed_integer=mixed, delta_mod3=mixed%3,
                bin_total=sum(map(sum,bins)), gp_stderr=run.stderr.strip())

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag",choices=["D2a","D2b","D2c"])
    parser.add_argument("gp")
    args=parser.parse_args()
    pairs={"D2a":(13,31),"D2b":(19,31),"D2c":(13,19)}
    assert (HERE / (args.tag+"-plan.md")).is_file()
    start=time.monotonic()
    result=probe(args.gp,*pairs[args.tag])
    result["elapsed_seconds"]=round(time.monotonic()-start,3)
    result["process_deadline_seconds"]=80
    (HERE/(args.tag+"-result.json")).write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result))
