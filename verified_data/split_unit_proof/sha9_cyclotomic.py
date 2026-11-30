"""Recompute ordinary cyclotomic BSD quotients for 53295337.a1 modulo 25 and 49.

Use Python 3.13 and PARI/GP; pass --gp with the path to gp if needed.
The full Neron period is the sole-component period. The Fricke identity,
integrality proof for twice the real modular symbol and rigorous scalar
Fourier bounds are in verified_data/ota_audit/benchmark_moments.py and
synthesis/nontrivial_sha_benchmark.md. Coprimality of the cusp denominator
with the conductor suffices for the Fricke identity, also for q^2 and q^3.
"""
import argparse
from fractions import Fraction
import json
from math import ceil, comb, floor, gcd
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ota_audit"))
import benchmark_moments as bounds


def gp_json(gp, source):
    result = subprocess.run(
        [gp, "-fq", "-s", "160M", "--default", "parisizemax=1600M"],
        input=source + "\n", text=True, capture_output=True, check=True,
    )
    return json.loads(result.stdout)


def paired_symbols(gp, denominator, period):
    assert gcd(denominator, bounds.N) == 1
    last, damping, error = bounds.numerical_parameters(denominator)
    source = r"""
    terms(d,L,z,S) = {
      my(E=ellinit([1,-1,0,94,9]), an=Vecsmall(ellan(E,L)), power=S, sums=vector(d));
      for(n=1,L, power=(power*z)\S; sums[1+n%d]+=(power*an[n])\n);
      sums
    };
    """
    sums = gp_json(gp, source + f"\nprint(terms({denominator},{last},{damping},{bounds.SCALE}))")
    cosine = [bounds.cos_scaled(j, denominator) for j in range(denominator)]
    real = [sum(v*cosine[(j*k) % denominator] for k, v in enumerate(sums))
            for j in range((denominator + 1)//2)]
    error = 4*(error + bounds.cos_error_units()*sum(map(abs, sums))/bounds.SCALE**2)
    width = 0
    symbols = {}
    for a in range(1, denominator):
        if gcd(a, denominator) != 1:
            continue
        b = -pow(bounds.N*a, -1, denominator) % denominator
        pair = real[min(a, denominator-a)] + real[min(b, denominator-b)]
        center = Fraction(2*pair, bounds.SCALE**2)
        low = min((center-error)/x for x in period)
        high = max((center+error)/x for x in period)
        if ceil(low) != floor(high):
            raise ArithmeticError(f"Rounding ambiguous at {a}/{denominator}")
        symbols[a] = ceil(low)
        width = max(width, high-low)
    return symbols, ceil(10**6*width)


def curve_inputs(gp, q):
    source = r"""
    inputs(q) = {
      my(E=ellinit([1,-1,0,94,9]), pts=[[0,3],[8,31]], h=log(1+q+O(q^9)));
      my(a=ellap(E,q), roots, R, Rcheck);
      if(E.disc!=-53295337 || ellglobalred(E)[1]!=53295337 || ellrootno(E)!=1 || !(a%q),
        error("bad curve or reduction type"));
      roots=select(x->valuation(x,q)==0,polrootspadic('X^2-a*'X+q,q,6));
      if(#roots!=1 || padicprec(roots[1],q)<2, error("unit root precision"));
      R=ellpadicregulator(E,q,7,pts)/h^2;
      Rcheck=ellpadicregulator(E,q,5,pts)/h^2;
      if(min(padicprec(R,q),padicprec(Rcheck,q))<2 || valuation(R-Rcheck,q)<2,
        error("height precision"));
      [a,lift(Mod(lift(roots[1]),q^2)),lift(Mod(lift(R),q^2))]
    };
    """
    return gp_json(gp, source + f"\nprint(inputs({q}))")


def evaluate(gp, q, period):
    modulus, depth = q**2, q**3
    ap, alpha, regulator = curve_inputs(gp, q)
    assert (alpha**2-ap*alpha+q) % modulus == 0 and alpha % q
    top_symbols, top_width = paired_symbols(gp, depth, period)
    lower_symbols, lower_width = paired_symbols(gp, modulus, period)
    top_sum = lower_sum = 0
    seen = set()
    for j in range(modulus):
        for t in range(1, q):
            a = pow(1+q, j, depth)*pow(t, modulus, depth) % depth
            seen.add(a)
            top_sum += comb(j, 2)*top_symbols[a]
            lower_sum += comb(j, 2)*lower_symbols[a % modulus]
    assert len(seen) == (q-1)*modulus
    # Stabilized mass at a/q^3 is alpha^-3 M(a/q^3) - alpha^-4 M(a/q^2).
    # Each rounded symbol is 2 M. Binomial(j,2) is well defined modulo q^2.
    inv = pow(alpha, -1, modulus)
    c2 = (inv**3*top_sum-inv**4*lower_sum)*pow(2, -1, modulus) % modulus
    euler = (1-inv)**2 % modulus
    quotient = c2*pow(euler*regulator, -1, modulus) % modulus
    return dict(q=q, modulus=modulus, ap=ap, alpha=alpha, euler=euler,
                regulator_gamma=regulator, c2=c2, quotient=quotient,
                paired_sums=[top_sum, lower_sum],
                enclosure_width_upper_millionths=[top_width, lower_width])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so arithmetic checks execute.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    gp = parser.parse_args().gp
    bounds.verify_pi()
    period = bounds.period_interval()
    result = dict(curve="53295337.a1", model=bounds.MODEL, basis=[[0,3], [8,31]],
                  gp_version=gp_json(gp, "print(version())"), python_version=sys.version.split()[0],
                  generator="1+q", branch="trivial", period="full real Neron",
                  rows=[evaluate(gp, q, period) for q in (5, 7)])
    print(json.dumps(result, separators=(",", ":")))
