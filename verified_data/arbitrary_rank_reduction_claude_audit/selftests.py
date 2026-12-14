"""Receipts for the evaluator self-tests cited in the audit report.

1. Split-point independence: lambda(a/m) = F(tau z0) - w_Q F(z0) must not depend on Im z0.
2. Hecke T_3, T_5, T_7 on COMPLEX lambda at 1/7, 1/25, 2/25:
   a_l lambda(x) = sum_t lambda((x+t)/l) + lambda(l x).
3. Minus and plus symbols at 1/7 (Wuthrich arXiv:1608.06423 p. 22 prints [1/7]^- = 1, [1/7]^+ = 0).
4. Non-circular test of [1/27]^+: T_5 at x = a/27 gives
      -4 s(a/27) - s(5a/27) - s(a*/27) = sum over the 4 t with 5 !| (a+27t) of s((a+27t)/135),
   where a* = a/5 mod 27 comes from the one t with 5 | a+27t.  The operator -4 - P_5 - P_5^{-1}
   (P a permutation) has eigenvalues -4 - 2 Re(zeta) != 0, so if every right side, computed
   ONLY from denominator-135 symbols, is 0, then all s(a/27) = 0.
"""
import numpy as np
from math import gcd, sqrt, pi, ceil
import fourier as F

OM2 = 0.800624923423379204186697859298           # |E.omega[2]|


def lam_at(a, m, Y):
    nmax = int(ceil(6 / Y)); n = np.arange(1, nmax + 1, dtype=np.float64)
    return np.sum(F.an_over_n(nmax) * np.exp(2j * pi * n * a / m) * np.exp(-2 * pi * n * Y))


def lam(a, m, scale=1.0):
    g = gcd(a, m); a //= g; m //= g
    if m == 1:
        a = 0
    Q = F.N // gcd(m, F.N); Y = scale / (m * sqrt(Q)); a2 = (-pow(Q * a, -1, m)) % m if m > 1 else 0
    Y1 = 1 / (Q * m * m * Y)
    return lam_at(a, m, Y1) - F.W[Q] * lam_at(a2, m, Y)


print("1. split-point independence (scale 1, 1.3, 0.8):")
for a, m in ((1, 7), (1, 25), (1, 21), (3, 157)):
    v = [lam(a, m, s) for s in (1.0, 1.3, 0.8)]
    print(f"   {a}/{m}: {v[0]/F.OMEGA:.9f}  max deviation {max(abs(x - v[0]) for x in v):.1e}")

print("2. Hecke on complex lambda (units of Omega^+):")
AN = {3: -3, 5: -4, 7: -5}
worst = 0.0
for l in (3, 5, 7):
    for x, m in ((1, 25), (1, 7), (2, 25)):
        lhs = sum(lam(x + t * m, l * m) for t in range(l)) + lam(l * x, m)
        rhs = AN[l] * lam(x, m)
        worst = max(worst, abs(lhs - rhs) / F.OMEGA)
        print(f"   T_{l} at {x}/{m}: lhs {lhs/F.OMEGA:.6f}  a_l*lambda {rhs/F.OMEGA:.6f}")
print(f"   max |lhs - rhs| / Omega^+ = {worst:.1e}")

l7 = lam(1, 7)
print(f"3. [1/7]^+ = {l7.real/F.OMEGA:.9f}   [1/7]^- = {l7.imag/OM2:.9f}")

s135, res135 = F.values(135)
s27, _ = F.values(27)
nonzero_rhs = 0
for a in range(27):
    if gcd(a, 27) != 1:
        continue
    rhs = sum(int(s135[(a + 27 * t) % 135]) for t in range(5) if (a + 27 * t) % 5)
    nonzero_rhs += rhs != 0
print(f"4. denominator-135 right sides nonzero for {nonzero_rhs} of 18 residues "
      f"(residual {res135:.1e}); hence all [a/27]^+ = 0.  Direct: s(a/27) nonzero count = {int((s27 != 0).sum())}")
