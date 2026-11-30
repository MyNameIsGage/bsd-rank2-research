"""Certify nine conductor-27 modular symbols and a signed Iwasawa upper bound."""

import argparse
from fractions import Fraction
from math import factorial
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "intervals"))
from certify import Ball, S, exact, pi_ball


N = 53295337
M = 27
LAST = 900000
SCALE = 10**36


def cos_ball(angle):
    # Taylor polynomial of degree 99 on [-pi,pi] (odd coefficients zero).
    v = exact(1)
    total = v
    for j in range(1, 50):
        v = (v*angle*angle).scale(-1, 2*j*(2*j-1))
        total = total+v
    return total.pad(exact(Fraction(4**100, factorial(100))).hi)


def main(gp):
    gp_text = f"""
e=ellinit([1,-1,0,94,9]); print(ellan(e,{LAST}));
print([ellrootno(e),elltors(e)[1],ellap(e,3),e.disc]);
"""
    # For every possible prime cyclic isogeny degree over Q, exhibit a
    # good Frobenius whose characteristic polynomial has no root mod p.
    gp_text += """
{for(i=1,12, my(q=[2,3,5,7,11,13,17,19,37,43,67,163][i]);forprime(l=2,200,if(l==q,next);my(a=ellap(e,l));if(#polrootsmod(x^2-a*x+l,q)==0,print([q,l,a]);break)))}
"""
    p = subprocess.run([gp, "-fq", "-s", "256000000"], input=gp_text,
                       capture_output=True, text=True, check=True)
    if p.stderr:
        raise RuntimeError(p.stderr)
    coeff, invariants, *witness = p.stdout.splitlines()
    a = json.loads(coeff)
    assert len(a) == LAST and json.loads(invariants) == [1, 1, 0, -N]
    witness = list(map(json.loads, witness))
    assert [w[0] for w in witness] == [2,3,5,7,11,13,17,19,37,43,67,163]
    for q, ell, trace in witness:
        assert not any((i*i-trace*i+ell) % q == 0 for i in range(q))
        assert trace == a[ell-1]

    pi = pi_ball()
    c = pi.scale(2)/exact(N).sqrt().scale(M)
    z = c.scale(-1).trans("exp")
    z0 = z.lo*SCALE//S
    assert z.hi*SCALE <= (z0+2)*S and 0 < z0 < SCALE
    residues = [0]*M
    power = SCALE
    for n, an in enumerate(a, start=1):
        power = power*z0//SCALE
        residues[n % M] += power*an//n
    # Each power errs by <= 3n/SCALE, and each rounded coefficient term
    # by another 1/SCALE. Deligne and d(n)<=2 sqrt(n) give |a_n|<=2n.
    rounding = exact(Fraction(3*LAST*(LAST+1)+LAST, SCALE)).hi
    tail = z.trans("ln").scale(LAST+1).trans("exp").scale(2)/(exact(1)-z)
    cosines = [cos_ball(pi.scale(2*(j if j<=M//2 else j-M), M)) for j in range(M)]
    record = json.loads((HERE / "intervals" / "53295337.a1.json").read_text())["53295337.a1"]
    lo, hi = map(Fraction, record["full_period"])
    omega = Ball(exact(lo).lo, exact(hi).hi)
    values = []
    intervals = []
    for j in range(9):
        u = pow(4, j, M)
        other = -pow(N*u, -1, M) % M
        total = exact(0)
        for k, residue in enumerate(residues):
            weights = cosines[u*k % M]+cosines[other*k % M]
            total += exact(Fraction(residue, SCALE))*weights
        normalized = total.pad(2*(rounding+tail.hi)).scale(2)/omega
        lower, upper = -(-normalized.lo//S), normalized.hi//S
        assert lower == upper
        values.append(lower)
        intervals.append(normalized.decimal_bounds(8))
    assert values == [1,0,0,-2,0,0,1,0,0]
    result = {"model": [1,-1,0,94,9], "N": N, "conductor_of_symbols": M,
              "generator": 4, "last_fourier_coefficient": LAST,
              "frobenius_witnesses_q_ell_trace": witness, "intervals": intervals,
              "doubled_real_symbols": values, "theta2_mod3_in_T": "T^6 mod T^9",
              "signed_analytic_lambda": 4, "signed_analytic_mu": 0}
    (HERE / "signed_bound.json").write_bytes((json.dumps(result, indent=2)+"\n").encode("ascii"))
    print(values)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gp", default="gp")
    main(p.parse_args().gp)
