"""Independent check (no PARI): a_p of 389a1 by direct point counting.

y^2 + y = x^3 + x^2 - 2x  <=>  (2y+1)^2 = f(x) := 4x^3 + 4x^2 - 8x + 1  (p odd),
so a_p = -sum_{x in F_p} (f(x) / p).  Legendre symbols come from a table of
squares mod p, so the only arithmetic is exact integer residues in numpy int64.
"""
import json
import sys
import numpy as np

B = 49009


def odd_primes(n):
    s = np.ones(n, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(p) for p in np.nonzero(s)[0] if p != 2]


def a_p(p):
    x = np.arange(p, dtype=np.int64)
    chi = -np.ones(p, dtype=np.int64)          # nonresidue by default
    chi[(x * x) % p] = 1                       # squares
    chi[0] = 0
    f = (4 * ((x * x % p) * x % p) + 4 * (x * x % p) - 8 * x + 1) % p
    return -int(chi[f].sum())


primes = odd_primes(B)
ss = []
for p in primes:
    a = a_p(p)
    assert a * a <= 4 * p, (p, a)              # Hasse sanity bound
    if a % p == 0:
        ss.append([p, a])
out = {"bound_exclusive": B, "odd_primes_checked": len(primes),
       "a_389": a_p(389), "supersingular": ss, "count": len(ss),
       "all_ap_zero": all(a == 0 for _, a in ss)}
json.dump(out, sys.stdout)
print()
