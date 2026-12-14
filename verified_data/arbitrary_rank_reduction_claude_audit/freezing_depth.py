"""Independent numerical check of the sharp freezing depth claim (proof.md, shifted-depth theorem):
the least D such that binom(eta(x), r) mod p^2 is constant on every ball x + p^D Z_p (x a unit)
equals floor(log_p r) + 3 for 1 <= r, computed with exact integer floor-log (no floats).
eta(x) = log_p(x)/log_p(1+p) is computed mod p^K by discrete log of x^(p-1) to base (1+p)^(p-1)."""
import numpy as np
from math import comb

def ilog(r, p):
    m = 0
    while p ** (m + 1) <= r:
        m += 1
    return m

def eta_table(p, K):
    """eta(x) mod p^(K-1) for every unit x mod p^K (eta depends on x mod p^K up to p^(K-1))."""
    mod = p ** K
    g = pow(1 + p, p - 1, mod)
    order = p ** (K - 1)                      # g generates 1 + pZ/p^K
    dlog = {}
    u = 1
    for e in range(order):
        dlog[u] = e; u = u * g % mod
    out = {}
    for x in range(1, mod):
        if x % p:
            out[x] = dlog[pow(x, p - 1, mod)]     # = eta(x) mod p^(K-1)
    return out

def least_depth(p, r, K):
    eta = eta_table(p, K)
    m2 = p * p
    w = {x: comb(e, r) % m2 for x, e in eta.items()}   # valid when K-1 >= needed eta precision
    for D in range(1, K):
        step = p ** D
        ok = True
        for x0 in range(1, step):
            if x0 % p == 0:
                continue
            vals = {w[x] for x in range(x0, p ** K, step)}
            if len(vals) > 1:
                ok = False; break
        if ok:
            return D
    return None

rows = []
for p, rs, K in ((5, range(1, 31), 7), (7, list(range(1, 14)) + [48, 49, 50], 6)):
    for r in rs:
        D = least_depth(p, r, K)
        pred = ilog(r, p) + 3
        rows.append((p, r, D, pred))
        print(p, r, "least depth", D, "predicted", pred, "OK" if D == pred else "MISMATCH", flush=True)
bad = [x for x in rows if x[2] != x[3]]
print("cases", len(rows), "mismatches", len(bad))
