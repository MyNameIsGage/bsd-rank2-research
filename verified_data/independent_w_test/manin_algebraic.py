"""Plus modular-symbol table for Gamma_0(N), N squarefree, from scratch (no verified_data
code): Manin symbols (c:d) in P^1(Z/N), 2-term, 3-term and star relations, Merel's Hecke
matrices, the joint a_p-eigen-functional (null vector of the stacked constraint matrix),
scaled by direct numerical period integrals of closed paths {inf -> a/N}.

Normalization:  M+(x) = Re(2 pi i int_{i inf}^{x} f) / Omega_0, Omega_0 = real period of the
identity component (computed by mpmath quadrature, compared with PARI E.omega[1]).
Manin symbol (c:d) = {g0 -> g inf} = M+(a/c) - M+(b/d) for g = [[a,b],[c,d]] in SL2(Z).

Index: P^1(Z/N) = prod_p P^1(F_p); component index t_p = d/c mod p if c != 0 mod p else p;
global index = mixed radix over the primes of N (radix p+1).
Output JSON with the same 'table' layout used by hsum_general.py (doubled integers checked).

Usage: python manin_algebraic.py a1 a2 a3 a4 a6 OUT.json --gp GP [--hecke 2 3 7 11 13]
"""
import json, math, subprocess, argparse, itertools
import numpy as np
import mpmath as mp


def factor_sqfree(N):
    ps, n, p = [], N, 2
    while p * p <= n:
        if n % p == 0:
            ps.append(p); n //= p
            assert n % p != 0, "not squarefree"
        p += 1
    if n > 1:
        ps.append(n)
    return ps


class P1:
    def __init__(self, N):
        self.N = N
        self.ps = factor_sqfree(N)
        self.rad = [p + 1 for p in self.ps]
        self.size = int(np.prod(self.rad))
        self.inv = {p: [0] + [pow(i, -1, p) for i in range(1, p)] for p in self.ps}

    def idx(self, c, d):
        k = 0
        for p, R in zip(self.ps, self.rad):
            cp, dp = c % p, d % p
            t = p if cp == 0 else (dp * self.inv[p][cp]) % p
            k = k * R + t
        return k

    def rep(self, k):
        """an integer pair (c,d) with gcd(c,d)=1 in class k"""
        comps = []
        for R in reversed(self.rad):
            comps.append(k % R); k //= R
        comps.reverse()
        N = self.N
        c = d = 0
        for p, t in zip(self.ps, comps):
            cp, dp = (0, 1) if t == p else (1, t)
            M = N // p
            e = M * pow(M, -1, p)  # CRT idempotent
            c = (c + cp * e) % N
            d = (d + dp * e) % N
        if c == 0:
            return 0, 1
        while math.gcd(c, d) != 1:
            d += N
        return c, d


def merel(p):
    out = []
    for a in range(1, p + 1):
        for d in range(1, p + 1):
            for b in range(0, a):
                if b == 0:
                    if a * d == p:
                        out.extend((a, 0, c, d) for c in range(d))
                    continue
                num = a * d - p
                if num >= 0 and num % b == 0 and num // b < d:
                    out.append((a, b, num // b, d))
    return out


def gp_data(gp, ainv, K, hecke):
    cmd = (f"E=ellinit({ainv});v=ellan(E,{K});for(i=1,#v,print(v[i]));"
           f"print(ellglobalred(E)[1]);print(E.omega[1]);")
    out = subprocess.run([gp, "-q", "-f", "-D", "parisizemax=1000000000"], input=cmd,
                         capture_output=True, text=True).stdout.split()
    an = [int(t) for t in out[:K]]
    return an, int(out[K]), out[K + 1]


def omega0(ainv):
    a1, a2, a3, a4, a6 = ainv
    b2 = a1 * a1 + 4 * a2; b4 = 2 * a4 + a1 * a3; b6 = a3 * a3 + 4 * a6
    mp.mp.dps = 30
    roots = mp.polyroots([4, b2, 2 * b4, b6], maxsteps=200, extraprec=200)
    e1 = max(mp.re(z) for z in roots if abs(mp.im(z)) < mp.mpf(10) ** -20)
    F = lambda t: 2 * t / mp.sqrt(4 * (e1 + t * t) ** 3 + b2 * (e1 + t * t) ** 2 + 2 * b4 * (e1 + t * t) + b6)
    val = 2 * mp.quad(F, [0, 1, 10, mp.inf])
    assert abs(mp.im(val)) < mp.mpf(10) ** -15, val
    return mp.re(val)


def cf_symbols(a, r, P):
    """list of Manin-symbol indices whose sum is {inf -> a/r} (0<a<r, gcd 1)"""
    out = [P.idx(1, 0)]
    qkm1, qk, k = 0, 1, 0
    x, y = r, a
    while y:
        t, rem = divmod(x, y)
        qkm1, qk = qk, t * qk + qkm1
        k += 1
        out.append(P.idx(qk, qkm1 if k % 2 == 1 else -qkm1))
        x, y = y, rem
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ainv", nargs=5, type=int)
    ap.add_argument("out")
    ap.add_argument("--gp", required=True)
    ap.add_argument("--hecke", nargs="*", type=int, default=[2, 3, 7, 11, 13])
    ap.add_argument("--check", nargs="*", type=int, default=[17, 19, 23, 29])
    ap.add_argument("--nscale", type=int, default=60)
    a = ap.parse_args()
    ainv = list(a.ainv)
    # N from PARI
    an_small, N, pari_om = gp_data(a.gp, str(ainv), 10, [])
    P = P1(N)
    n = P.size
    hecke = [p for p in a.hecke if N % p]
    checks = [p for p in a.check if N % p]
    K = int(9 * N * 3) + 100  # enough for closed paths with lower-left up to 3N
    an, N2, pari_om = gp_data(a.gp, str(ainv), max(K, max(hecke + checks) + 1), [])
    assert N2 == N
    ap_ = {p: an[p - 1] for p in hecke + checks}

    # constraint rows (sparse) -> accumulate normal matrix A^T A
    rows = []
    reps = [P.rep(k) for k in range(n)]
    for k, (c, d) in enumerate(reps):
        rows.append({k: 1.0, P.idx(d, -c): 1.0})                        # 2-term
        r3 = {}
        for j in (k, P.idx(d, -c - d), P.idx(-c - d, c)):
            r3[j] = r3.get(j, 0) + 1.0
        rows.append(r3)                                                  # 3-term
        if P.idx(-c, d) != k:
            rows.append({k: 1.0, P.idx(-c, d): -1.0})                   # plus (star)
    X = {p: merel(p) for p in hecke + checks}
    for p in hecke:
        for k, (c, d) in enumerate(reps):
            r = {k: -float(ap_[p])}
            for (m0, m1, m2, m3) in X[p]:
                j = P.idx(c * m0 + d * m2, c * m1 + d * m3)
                r[j] = r.get(j, 0) + 1.0
            rows.append(r)
    AtA = np.zeros((n, n))
    for r in rows:
        ks = np.fromiter(r.keys(), dtype=np.int64); vs = np.fromiter(r.values(), dtype=np.float64)
        AtA[np.ix_(ks, ks)] += np.outer(vs, vs)
    w, V = np.linalg.eigh(AtA)
    v = V[:, 0]
    gap = [float(w[0]), float(w[1]), float(w[2])]

    # scale by closed paths {inf -> a/N}: gamma=[[a,beta],[N,delta]], int_{z0}^{gamma z0}
    Om = omega0(ainv); Omf = float(Om)
    nn = np.arange(1, K + 1, dtype=np.float64)
    cc = np.array(an[:K], dtype=np.float64) / nn
    def Phi(z):
        return np.sum(cc * np.exp(2j * np.pi * nn * z))
    num, alg = [], []
    for aa in range(1, N):
        if math.gcd(aa, N) != 1:
            continue
        delta = pow(aa, -1, N)
        z0 = (-delta + 1j) / N
        z1 = aa / N + 1j / N
        val = (Phi(z1) - Phi(z0)).real / Omf
        # {inf -> a/N} via continued fraction of a/N
        s = sum(v[j] for j in cf_symbols(aa, N, P))
        num.append(val); alg.append(s)
        if len(num) >= a.nscale:
            break
    num = np.array(num); alg = np.array(alg)
    scale = float(np.dot(num, alg) / np.dot(alg, alg))
    resid = float(np.max(np.abs(num - scale * alg)))
    T = scale * v
    T2r = np.round(2 * T)
    maxdev = float(np.max(np.abs(2 * T - T2r)))
    T2 = T2r.astype(np.int64)

    # exact integer checks of all relations on the rounded doubled table
    fails = {"two_term": 0, "three_term": 0, "plus": 0}
    for k, (c, d) in enumerate(reps):
        if T2[k] + T2[P.idx(d, -c)] != 0: fails["two_term"] += 1
        if T2[k] + T2[P.idx(d, -c - d)] + T2[P.idx(-c - d, c)] != 0: fails["three_term"] += 1
        if T2[k] != T2[P.idx(-c, d)]: fails["plus"] += 1
    hk = {}
    for p in hecke + checks:
        bad = 0
        for k, (c, d) in enumerate(reps):
            s = sum(int(T2[P.idx(c * m0 + d * m2, c * m1 + d * m3)]) for (m0, m1, m2, m3) in X[p])
            if s != ap_[p] * int(T2[k]): bad += 1
        hk[p] = bad
    # numerical check of closed paths {inf -> a/(2N)}, {inf -> a/(3N)} not used for scaling
    extra = []
    for mult in (2, 3):
        D = mult * N
        cnt = 0
        for aa in range(1, D):
            if math.gcd(aa, D) != 1: continue
            delta = pow(aa, -1, D)
            z0 = (-delta + 1j) / D; z1 = aa / D + 1j / D
            val = (Phi(z1) - Phi(z0)).real / Omf
            s = sum(int(T2[j]) for j in cf_symbols(aa, D, P)) / 2
            extra.append(abs(val - s)); cnt += 1
            if cnt >= 25: break
    res = {
        "curve": ainv, "N": N, "primes": P.ps, "n_symbols": n, "hecke_used": hecke,
        "hecke_checked_not_used": checks, "a_p": {str(k): v for k, v in ap_.items()},
        "eigen_gap_AtA": gap, "scale": scale, "scale_fit_max_residual": resid,
        "n_scale_paths": len(num), "omega0_mpmath": mp.nstr(Om, 25), "omega0_pari": pari_om,
        "max_distance_from_half_integer_before_rounding": maxdev,
        "relation_failures_after_rounding": fails, "hecke_failures_after_rounding": hk,
        "extra_closed_path_max_error": float(max(extra)) if extra else None,
        "index_convention": "mixed radix over primes of N (radix p+1); component d/c mod p, or p for (0:1)",
        "table": [int(x) / 2 for x in T2],
    }
    json.dump(res, open(a.out, "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "table"}, indent=1))


if __name__ == "__main__":
    main()
