"""Exploration: layer n = 2 (denominator p^3) gives L^- mod p (synthesis/signed_c2_p107.md):
    theta_2 == (-1)^(1+1) omega_2^- L^- = Phi_p(1+T) L^-  (mod omega_2).
Tests the height-side prediction of c2^- (padic_bsd_predict.gp) at small supersingular p.
Independent j-route from theta1.py: walk powers of 1+p from Teichmuller lifts.

    python -B layer2_probe.py 107 599 1049
"""
import concurrent.futures
import ctypes
import json
import sys
import tempfile
import time
from fractions import Fraction
from math import comb

import theta1 as T1

K = 4


def phi_series(p, m):
    e = p ** (m - 1)
    return [Fraction(sum(comb(i * e, r) for i in range(p))) for r in range(K)]


def mul(f, g):
    return [sum(f[i] * g[r - i] for i in range(r + 1)) for r in range(K)]


def inv_series(f):
    g = [Fraction(0)] * K
    g[0] = 1 / f[0]
    for r in range(1, K):
        g[r] = -sum(f[i] * g[r - i] for i in range(1, r + 1)) / f[0]
    return g


def main():
    edges, sha, _ = T1.load_edges()
    out = []
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as d:
        lib, _ = T1.compile_native(d)
        dll = ctypes.CDLL(str(lib))
        f = dll.walk_bins
        f.restype = None
        f.argtypes = [T1.U64, T1.U64, T1.U64, ctypes.POINTER(T1.U64), T1.U64,
                      ctypes.POINTER(T1.I8), ctypes.POINTER(T1.I64)]
        for p in map(int, sys.argv[1:]):
            n, m, q = 2, p ** 3, p ** 2
            # Teichmuller lifts mod p^3, one from each pair {w, -w}
            reps = sorted({min(pow(a, q, m), m - pow(a, q, m)) for a in range(1, p)})
            assert len(reps) == (p - 1) // 2
            chunks = [reps[i::32] for i in range(32)]

            def work(c):
                h = (T1.I64 * (q + 1))()
                arr = (T1.U64 * len(c))(*c)
                f(p, m, q, arr, len(c), edges, h)
                return list(h)
            t0 = time.perf_counter()
            with concurrent.futures.ThreadPoolExecutor(max_workers=28) as pool:
                parts = list(pool.map(work, [c for c in chunks if c]))
            hist = [sum(col) for col in zip(*parts)]
            assert hist[q] == 0, "walk did not close"
            hist = hist[:q]
            S = [sum(comb(j, k) * v for j, v in enumerate(hist)) for k in range(K)]
            assert S[0] == 0 and S[1] % p ** 2 == 0
            L = mul([Fraction(s) for s in S], inv_series(phi_series(p, 1)))
            res = [x.numerator * pow(x.denominator, -1, p) % p for x in L]
            row = {"p": p, "layer": 2, "sign": "-", "c_minus_mod_p_connected": res,
                   "c2_minus_connected": res[2], "S1_mod_p2": S[1] % p ** 2,
                   "seconds": round(time.perf_counter() - t0, 2)}
            print(json.dumps(row), flush=True)
            out.append(row)
    return out


if __name__ == "__main__":
    main()
