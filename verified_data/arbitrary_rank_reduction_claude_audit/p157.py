"""Claude's independent rank-four computation at p = 157 on 234446a1.

1. Cross-validate the CF walk over the Manin table against DIRECT Fourier symbols at every
   residue of the denominators 125, 343, 1331, 2197, 157 and 157^2 (the latter needs 4.77e7
   coefficients, no Manin relations at all).
2. Direct depth-three sum (definition of the measure, reduced mod p^2) over all 157^3 units:
   c_0..c_4, M_0..M_4.  Symbols at b/157^3 come from the CF walk; b/157^2 and b/157 directly.
3. Per-parent comparison with the paired depth-two formula of Codex's theorem, computing
   S_b = sum_t t s((b + p^2 t)/p^3) mod p from the same depth-three symbols, and comparison
   with Codex's parents.csv columns (read as data only).
"""
import csv, json, sys, time
import numpy as np
from math import comb
import fourier as F
from manin_table import cf_eval, SP

p = 157; m1, m2, m3 = p, p * p, p ** 3
AN = np.load(SP + "an.npy")
table = np.load(SP + "manin_table.npy")
out = {}

# 1. CF walk vs direct Fourier
checks = {}
for m in (125, 343, 1331, 2197, m1, m2):
    t = time.time()
    direct, res = F.values(m)
    xs = np.array([x for x in range(1, m) if np.gcd(x, m) == 1])
    walk = cf_eval(table, xs, np.full(len(xs), m))
    checks[m] = dict(cusps=len(xs), mismatches=int(np.count_nonzero(walk != direct[xs])),
                     residual=res, seconds=round(time.time() - t, 1))
    print(m, checks[m], flush=True)
out["cf_vs_fourier"] = checks
s1, _ = F.values(m1); s2, _ = F.values(m2)

# 2. depth-three symbols and direct sums
t = time.time()
b = np.arange(1, m3, dtype=np.int64); b = b[b % p != 0]
s3 = cf_eval(table, b, np.full(len(b), m3))
out["depth3_seconds"] = round(time.time() - t, 1)
# Distribution relation (Hecke at p): sum_t s((x + t)/p) = a_p s(x) - s(p x), x = b/p^2
ap = int(AN[p - 1])
S3full = np.zeros(m3, np.int64); S3full[b] = s3
bb = np.arange(1, m2); bb = bb[bb % p != 0]
child = sum(S3full[(bb + t * m2) % m3] for t in range(p))
out["distribution_failures_depth3"] = int(np.count_nonzero(child != ap * s2[bb] - s1[bb % m1]))
b1 = np.arange(1, m1)
child2 = sum(s2[(b1 + t * m1) % m2] for t in range(p))
s0 = F.values(1)[0][0]
out["distribution_failures_depth2"] = int(np.count_nonzero(child2 != ap * s1[b1] - s0))


def powmod(x, e, m):
    r = np.ones_like(x); x = x % m
    while e:
        if e & 1: r = r * x % m
        x = x * x % m; e >>= 1
    return r


alpha = [x for x in range(m2) if x % p and (x * x - ap * x + p) % m2 == 0]; assert len(alpha) == 1
alpha = alpha[0]; ia = pow(alpha, -1, m2)
# eta mod p^2
z = (powmod(b, p - 1, m3) - 1) // p
inv2 = pow(2, -1, m2)
num = (z - p * (z * z % m2) * inv2) % m2
den = (1 - p * inv2) % m2
y = num * pow((p - 1) * den % m2, -1, m2) % m2
assert np.all(powmod(np.full(len(y), 1 + p, np.int64), 1, m3) > 0)
# check (1+p)^((p-1)y) == b^(p-1) mod p^3 for all units
g = powmod(np.full(len(b), 1 + p, np.int64), p - 1, m3)
lhs = np.ones_like(y); base = g.copy(); e = y.copy()
for _ in range(16):
    lhs = np.where(e & 1, lhs * base % m3, lhs); base = base * base % m3; e >>= 1
assert np.all(lhs == powmod(b, p - 1, m3)), "eta check failed"
mass0 = (pow(ia, 3, m2) * s3 - pow(ia, 4, m2) * s2[b % m2]) % m2        # c_inf * mu_3
M = [int(np.sum(mass0 * powmod(y, j, m2) % m2) % m2) for j in range(5)]
ic = pow(2, -1, m2)
fall = [np.ones_like(y)]
for j in range(4):
    fall.append(fall[-1] * ((y - j) % m2) % m2)
c = [int(np.sum(mass0 * fall[j] % m2 * (pow(comb(j, j) * __import__('math').factorial(j), -1, m2) * ic % m2) % m2) % m2)
     for j in range(5)]
out.update(p=p, ap=ap, alpha_mod_p2=alpha, M_mod_p2=M, c_mod_p2=c,
           c4_stirling=(M[4] - 6 * M[3] + 11 * M[2] - 6 * M[1]) * pow(48, -1, m2) % m2,
           c4_over_p=c[4] // p if c[4] % p == 0 else None)

# 3. paired depth-two formula of the audited theorem, per parent
S = np.zeros(m2, np.int64)
for tt in range(p):
    S = (S + tt * S3full[(np.arange(m2) + tt * m2) % m3]) % p
pb = bb[2 * bb < m2]
ypb = y[np.searchsorted(b, pb)]                      # eta(b) for b < p^2 (same mod p^2 at depth 3)
mu2 = (ia ** 2 * s2[pb] - pow(ia, 3, m2) * s1[pb % m1]) % m2   # c_inf * mu_2
F4 = ypb * (ypb - 1) % m2 * ((ypb - 2) % m2) % m2 * ((ypb - 3) % m2) % m2 * pow(24, -1, m2) % m2
dF4 = (4 * ypb ** 3 - 18 * ypb ** 2 + 22 * ypb - 6) % p * pow(24, -1, p) % p
const = int(np.sum(2 * F4 * mu2 % m2 * ic % m2) % m2)
corr = int(np.sum(2 * p * (pow(ia, 3, p) * dF4 % p * np.array([pow(int(x), -1, p) for x in pb]) % p
                           * S[pb] % p * pow(2, -1, p) % p)) % m2)
out["paired"] = dict(pairs=len(pb), constant=const, correction=corr, total=(const + corr) % m2)

# compare with Codex's parents.csv (data only)
path = sys.argv[1] if len(sys.argv) > 1 else None
if path:
    rows = list(csv.DictReader(open(path)))
    mism = {"s2": 0, "s1": 0, "S": 0, "eta": 0}
    for r in rows:
        bi = int(r["b"])
        mism["s2"] += int(r["s2"]) != int(s2[bi])
        mism["s1"] += int(r["s1"]) != int(s1[bi % m1])
        mism["S"] += int(r["S"]) != int(S[bi])
        mism["eta"] += int(r["eta"]) != int(y[np.searchsorted(b, bi)])
    out["codex_parents_compare"] = dict(rows=len(rows), mismatches=mism)
print(json.dumps(out, indent=1))
with open("p157.json", "w", newline="\n") as f:
    json.dump(out, f, indent=1)
