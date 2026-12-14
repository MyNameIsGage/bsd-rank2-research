"""Direct depth-three evaluation of c_0..c_4 and M_0..M_4 for 234446a1 at p = 5, 7, 11, 13 (and
any p with p^3 small enough), from Fourier symbols ONLY: no Manin table, no Hecke rows, no Taylor
step, no pairing.  Also Hecke-relation tests T_3, T_5, T_7 on the plus symbols used.

Measure (Mazur-Tate-Teitelbaum, full period Omega_E = 2 Omega^+):
  mu(b + p^k Z_p) = (alpha^-k s(b/p^k) - alpha^-(k+1) s(b/p^(k-1))) / c_inf,  c_inf = 2,
  c_r = sum_{b mod p^3, p !| b} mu_3(b) * binom(eta(b), r)  (mod p^2),  r < p,
  M_j = sum c_inf mu_3(b) eta(b)^j (mod p^2),  eta(b) = log_p(b)/log_p(1+p).
eta mod p^2 is constant on b + p^3 Z_p, and binom(., r) mod p^2 depends only on eta mod p^2 when
r < p, so the depth-three Riemann sum is exact mod p^2 for an integral measure.
"""
import json
import sys
import numpy as np
from math import gcd, comb
import fourier as F

AN = np.load("C:/Users/BanyAI/AppData/Local/Temp/claude/s/780902897901/scratchpad/an.npy")
CINF = 2
_cache = {}


def sym(m):
    if m not in _cache:
        _cache[m] = F.values(m)
    return _cache[m][0]


def s_at(num, den):
    g = gcd(num, den); num //= g; den //= g
    return 0 if den == 1 and False else int(sym(den)[num % den]) if den > 1 else int(sym(1)[0])


def eta_mod_p2(b, p):
    """log_p(b)/log_p(1+p) mod p^2 via z = (b^(p-1) - 1)/p mod p^2 (valid for p >= 5)."""
    m3 = p ** 3
    z = (pow(b, p - 1, m3) - 1) // p
    m2 = p * p
    inv2 = pow(2, -1, m2)
    num = (z - p * z * z * inv2) % m2                   # log(1+pz)/p  mod p^2, times 1/(p-1) below
    den = (1 - p * inv2) % m2                            # log(1+p)/p mod p^2
    y = num * pow((p - 1) * den % m2, -1, m2) % m2
    # independent check: (1+p)^((p-1) y) == b^(p-1) mod p^3
    assert pow(1 + p, (p - 1) * y, m3) == pow(b, p - 1, m3), (b, p)
    return y


def unit_root(ap, p):
    m2 = p * p
    r = [x for x in range(m2) if x % p and (x * x - ap * x + p) % m2 == 0]
    assert len(r) == 1
    return r[0]


def run(p):
    ap = int(AN[p - 1]); m2 = p * p; m3 = p ** 3
    alpha = unit_root(ap, p); ia = pow(alpha, -1, m2); ic = pow(CINF, -1, m2)
    s3, s2 = sym(m3), sym(m2)
    M = [0] * 5; c = [0] * 5
    for b in range(1, m3):
        if b % p == 0:
            continue
        mass0 = (pow(ia, 3, m2) * int(s3[b]) - pow(ia, 4, m2) * int(s2[b % m2])) % m2   # c_inf * mu_3
        y = eta_mod_p2(b, p)
        for j in range(5):
            M[j] = (M[j] + mass0 * pow(y, j, m2)) % m2
            c[j] = (c[j] + mass0 * ic * comb(y, j)) % m2
    # Stirling cross-check computed from the moments
    c4_stirling = (M[4] - 6 * M[3] + 11 * M[2] - 6 * M[1]) * pow(24 * CINF, -1, m2) % m2
    # Hecke relations on the symbols used: a_l s(x) = sum_t s((x+t)/l) + s(l x), x = b/p^2
    hecke_fail = 0
    for l in (3, 5, 7):
        if l == p:
            continue
        for b in range(1, m2):
            if b % p == 0:
                continue
            lhs = sum(s_at(b + t * m2, l * m2) for t in range(l)) + s_at(l * b, m2)
            hecke_fail += lhs != int(AN[l - 1]) * int(s2[b])
    res = max(_cache[m][1] for m in (m2, m3))
    out = dict(p=p, ap=ap, alpha_mod_p2=alpha, c_mod_p2=c, M_mod_p2=M, c4_stirling=c4_stirling,
               hecke_failures=hecke_fail, max_rounding_residual=res)
    print(json.dumps(out))
    return out


if __name__ == "__main__":
    rows = [run(int(p)) for p in sys.argv[1:]]
    if len(sys.argv) > 1:
        with open("small_primes.json", "w", newline="\n") as f:
            json.dump(rows, f, indent=1)
