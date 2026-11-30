"""Certify the tame quadratic coefficient mod 3 for 53295337.a1, using PARI/GP.

Run python -B verified_data/ota_audit/benchmark_moments.py --gp PATH_TO_GP
from any directory. All error bounds and the Neron-period enclosure are computed
here. The only external calculation is exact elliptic curve arithmetic in
PARI/GP. At prime level every cusp a/r in this script is equivalent to 0.
Its rational torsion image is zero. The rational isogeny class has one curve,
so the semistable optimal Manin constant is ±1. These facts put the integral
in the Neron period lattice and permit exact integer recognition for ±a.
"""

import argparse
from fractions import Fraction as Q
import json
from math import factorial, isqrt
from pathlib import Path
import subprocess


N = 53295337
MODEL = [1, -1, 0, 94, 9]
SCALE = 10**28
PRIMES = (811, 2377, 2521, 2593)
PI_LOW = Q("3.14159265358979323846264338327950288419716939937510")
PI_HIGH = PI_LOW + Q(1, 10**50)


def atan_interval(d):
    terms = 40
    partial = sum(Q((-1)**j, (2*j + 1)*d**(2*j + 1)) for j in range(terms))
    return partial, partial + Q(1, (2*terms + 1)*d**(2*terms + 1))


def verify_pi():
    a, b = atan_interval(5)
    c, d = atan_interval(239)
    assert PI_LOW < 16*a-4*d < 16*b-4*c < PI_HIGH


def sqrt_interval(x):
    lower = isqrt(x.numerator*SCALE**2 // x.denominator)
    return Q(lower, SCALE), Q(lower + 1, SCALE)


def period_interval():
    # Single real root e of 4x^3-3x^2+376x+36. Its derivative is positive.
    lo, hi = Q(-1), Q(0)
    for _ in range(90):
        x = (lo + hi)/2
        if ((4*x-3)*x+376)*x+36 < 0:
            lo = x
        else:
            hi = x
    # Complete real period, using the real AGM for a cubic with one real root.
    def d_squared(x):
        return 3*x*x - Q(3, 2)*x + 94
    dl = sqrt_interval(d_squared(hi))[0]
    du = sqrt_interval(d_squared(lo))[1]
    al = au = Q(1)
    bl = sqrt_interval((1 + (3*lo-Q(3, 4))/(2*dl))/2)[0]
    bu = sqrt_interval((1 + (3*hi-Q(3, 4))/(2*du))/2)[1]
    for _ in range(8):
        al, bl = (al + bl)/2, sqrt_interval(al*bl)[0]
        au, bu = (au + bu)/2, sqrt_interval(au*bu)[1]
    lower = PI_LOW/(sqrt_interval(du)[1]*au)
    upper = PI_HIGH/(sqrt_interval(dl)[0]*bl)
    assert Q("1.2053311470355926288757") < lower < upper < Q("1.2053311470355926288758")
    return lower, upper


def exp_neg_partial(x, degree):
    term = Q(1)
    total = term
    for j in range(1, degree + 1):
        term *= -x/j
        total += term
    return total


def numerical_parameters(r):
    sqrt_lo, sqrt_hi = sqrt_interval(Q(N))
    c_lo, c_hi = 2*PI_LOW/(r*sqrt_hi), 2*PI_HIGH/(r*sqrt_lo)
    # Enclose z=exp(-2*pi/(r*sqrt(N))) by the alternating Taylor bounds.
    zl, zu = exp_neg_partial(c_hi, 9), exp_neg_partial(c_lo, 10)
    k = int(SCALE*zl)
    assert 0 < zl <= zu < 1 and SCALE*zu <= k+2
    last = 20*1163*r
    assert c_lo * last >= 20
    # exp(20)>480000000 by its positive Taylor series.
    assert sum(Q(20**j, factorial(j)) for j in range(70)) > 480000000
    tail = 2 / (480000000*(1-zu))
    rounding = Q(3*last*(last+1) + last, SCALE)
    return last, k, tail + rounding


def cos_scaled(j, r):
    # Integer Taylor evaluation with common denominator SCALE and certified bound.
    j = j if 2*j <= r else j-r
    x = int(2*j*PI_LOW*SCALE/r)
    term = SCALE
    total = term
    for k in range(1, 41):
        term = (-term*x*x) // (SCALE*SCALE*(2*k-1)*2*k)
        total += term
    return total


def cos_error_units():
    err = total = Q(0)
    for k in range(1, 41):
        err = 1 + err*16/((2*k-1)*2*k)
        total += err
    # Two units cover rounding theta and the width of the pi enclosure.
    return 2 + total + Q(4**81*SCALE, factorial(81))


GP_KERNEL = r"""
check(r,L,z0,S) = {
  my(E=ellinit([1,-1,0,94,9]), G=ellgroup(ellinit([1,-1,0,94,9],r)));
  if(!isprime(r) || (r-1)%9 || #G!=2 || G[2]%3, error("not eligible"));
  if(E.disc != -53295337 || ellrootno(E)!=1, error("curve invariants"));
  my(an=Vecsmall(ellan(E,L)), powers=S, sums=vector(r));
  for(n=1,L,
    powers=(powers*z0)\S;
    sums[1+n%r]+=(powers*an[n])\n;
  );
  print([lift(znprimroot(r)),G,sums]);
};
"""


def verify_sample(gp):
    command = r"""
{E=ellinit([1,-1,0,94,9]);
  if(ellglobalred(E)[1]!=53295337 || !isprime(53295337), error("level"));
  if(elltors(E)[1]!=1 || #ellisomat(E,0,1)[1]!=1, error("period lattice"));
  v=List();forprime(r=5,2593,if(r%9!=1,next);my(G=ellgroup(ellinit([1,-1,0,94,9],r)));
  if(#G==2 && G[2]%3==0,listput(v,r)));print(Vec(v));}
"""
    run = subprocess.run([gp, "-fq"], input=command, capture_output=True,
                         text=True, check=True)
    if tuple(json.loads(run.stdout)) != PRIMES:
        raise ArithmeticError("First four eligible primes disagree with the recorded sample")


def read_fourier_sums(gp, r, last, lower):
    text = GP_KERNEL + f'\niferr(check({r},{last},{lower},{SCALE}),err,print(err);quit(1));\n'
    run = subprocess.run([gp, "-fq", "-s", "240M", "--default", "parisizemax=3800M"],
                         input=text, capture_output=True, text=True)
    if run.returncode != 0:
        raise RuntimeError(f"PARI/GP failed at r={r}: {run.stderr}\n{run.stdout}")
    numbers = json.loads(run.stdout)
    if len(numbers) != 3 or len(numbers[2]) != r:
        raise RuntimeError("Unexpected output from elliptic Fourier-coefficient calculation")
    return numbers


def verify(r, gp, period):
    last, z0, fourier_error = numerical_parameters(r)
    gen, group, sums = read_fourier_sums(gp, r, last, z0)
    cosines = [cos_scaled(j, r) for j in range(r)]
    cosine_error = cos_error_units()*sum(abs(a) for a in sums)/SCALE**2
    half = (r-1)//2
    # Real part of the truncated Fourier integral for a and -a agrees.
    real_sums = [0] + [
        sum(a*cosines[(u*k) % r] for k, a in enumerate(sums))
        for u in range(1, half+1)
    ]
    err = (fourier_error + cosine_error)*4
    omega_lo, omega_hi = period
    bins = [0, 0, 0]
    units = set()
    a = 1
    worst_width = Q(0)
    for exponent in range(half):
        b = -pow(N*a, -1, r) % r
        i, j = min(a, r-a), min(b, r-b)
        # This is 2*Re(integral)/Omega, known integral for each cusp. The
        # class also contains -a and hence its single all-unit plus bin gets
        # exactly this integer from the pair.
        center = Q(2*(real_sums[i]+real_sums[j]), SCALE**2)
        left = min((center-err)/omega_lo, (center-err)/omega_hi)
        right = max((center+err)/omega_lo, (center+err)/omega_hi)
        v = -((-left.numerator)//left.denominator)
        if v != right.numerator//right.denominator:
            raise ArithmeticError(f"No unique integer at r={r}, a={a}")
        worst_width = max(worst_width, right-left)
        bins[exponent % 3] += v
        units.update((a, r-a))
        a = a*gen % r
    assert len(units) == r-1 and a == r-1
    moments = [sum(bins) % 3, sum(((-i) % 3)*v for i, v in enumerate(bins)) % 3,
               bins[1] % 3]   # binom(-i mod 3,2) is 1 exactly at i=1
    width_bound = -((-worst_width.numerator*1000000)//worst_width.denominator)
    return {"r": r, "g": gen, "group": group, "last": last, "plus_bins": bins,
            "moments": moments, "interval_width_upper_millionths": width_bound}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--primes", type=int, nargs="+", default=PRIMES)
    args = parser.parse_args()
    verify_pi()
    verify_sample(args.gp)
    period = period_interval()
    receipt = json.loads(Path(__file__).with_name("benchmark_receipt.json").read_bytes())
    expected = {row["r"]: row for row in receipt["rows"]}
    assert tuple(expected) == PRIMES
    for r in args.primes:
        row = verify(r, args.gp, period)
        if r in expected and row != expected[r]:
            raise ArithmeticError(f"Certified output differs from the receipt at r={r}")
        print(json.dumps(row), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all arithmetic checks execute.")
    main()
