"""Quadratic coefficient c2 = [T^2] L_q(E,T) mod q for 389a1, full real period (Claude, 2026-12-01).

Derivation (independent of the Codex unit-disk code). With F(y) = y(y-1)/2 and l(x) = log_q(x/omega(x))/log_q(1+q),
c2 = int F(l(x)) dmu. Since l(x) mod q depends only on x mod q^2,
    c2 = sum_{b in (Z/q^2)^x} F(l(b)) mu(b + q^2 Z_q)   (mod q),
    mu(b + q^2 Z_q) = (alpha^-2 s(b/q^2) - alpha^-3 s(b/q)) / 2,
with s the plus symbol on {oo -> x} in identity-component period units and the 1/2 converting to the full period.
The alpha^-3 term depends on b mod q only, and l runs over every residue on each fibre b = c mod q, so it
contributes alpha^-3 s(c/q) sum_{y mod q} F(y) = 0 (q > 3). Hence
    c2 = alpha^-2 / 2 * sum_b F(l(b)) s(b/q^2)   (mod q),   alpha = a_q (mod q).
l is a homomorphism (Z/q^2)^x -> Z/q with l(b) = ((b^(1-q) mod q^2) - 1)/q (mod q). Writing b = g^k for a
generator g of (Z/q^2)^x gives l(b) = k l(g); the sum is binned by k mod q with the kurihara_length2 kernel
(plus symmetry: k and k + phi(q^2)/2 give b and -b, and q | phi(q^2)/2).

usage: python c2_mod_q.py 5 7 11 13 139 16231 48869"""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "kurihara_length2"))
import numpy as np
import mslib

AP = None


def ap(q):
    # trace a_q by point count on 389a1 for small q, otherwise supplied table (checked in GP separately)
<<<<<<< HEAD
    return {5: -3, 7: -5, 11: -4, 13: -3, 139: 16, 149: 10, 16231: 128, 48869: -400}[q]
=======
    return {5: -3, 7: -5, 11: -4, 13: -3, 139: 16, 149: 10, 16231: 128, 48859: 96, 48869: -400}[q]
>>>>>>> claude-track


def generator_mod_q2(q):
    n = q * q
    for g in range(2, 10000):
        if pow(g, (q - 1), q) != 1:
            continue
        # primitive root mod q?
        m, fs, f = q - 1, [], 2
        while f * f <= m:
            if m % f == 0:
                fs.append(f)
                while m % f == 0:
                    m //= f
            f += 1
        if m > 1:
            fs.append(m)
        if any(pow(g, (q - 1) // f, q) == 1 for f in fs):
            continue
        if pow(g, q - 1, n) != 1:  # primitive mod q^2 as well
            return g
    raise ValueError


def ell(b, q):
    n = q * q
    u = pow(b, 1 - q + q * (q - 1), n)  # b^(1-q) mod q^2 (exponent made positive)
    assert (u - 1) % q == 0
    return ((u - 1) // q) % q


def c2_mod_q(q, phi, inv, nchunks=4096):
    n = q * q
    g = generator_mod_q2(q)
    lg = ell(g, q)
    kend = q * (q - 1) // 2
    kstep = (kend + nchunks - 1) // nchunks
    starts = np.array([pow(g, t * kstep, n) for t in range(nchunks)], dtype=np.int64)
    t0 = time.time()
    S = mslib.witness_bins(n, g, q, starts, kstep, kend, phi, inv).sum(axis=0)  # S[j] over k with (-k mod q) = j
    S = [2 * int(x) for x in S]  # plus symmetry: add the -b half
    secs = time.time() - t0
    tot = 0
    for j, s in enumerate(S):
        k = (-j) % q
        y = (k * lg) % q
        tot += (y * (y - 1) // 2) * s
    alpha = ap(q) % q
    c2 = (tot % q) * pow(alpha, -2, q) * pow(2, -1, q) % q
    return dict(q=q, g_mod_q2=g, l_g=lg, a_q=ap(q), terms=q * (q - 1), sum_bins=sum(S), c2_mod_q=c2, seconds=round(secs, 2))


if __name__ == "__main__":
    phi, inv = mslib.load_table(), mslib.inverse_table()
    out = []
    for q in map(int, sys.argv[1:]):
        r = c2_mod_q(q, phi, inv)
        print(r, flush=True)
        out.append(r)
    path = os.path.join(HERE, "c2_mod_q.json")
    old = json.load(open(path)) if os.path.exists(path) else []
    keep = [x for x in old if x["q"] not in {r["q"] for r in out}]
    json.dump(sorted(keep + out, key=lambda x: x["q"]), open(path, "w"), indent=1)
