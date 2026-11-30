"""Ray-bin evaluator for squarefree N (implementation B, composite-conductor version).
Same continued-fraction path sum as hsum.py; the Manin-symbol index is the mixed-radix
index of manin_algebraic.py.  Nothing from verified_data/ outside this directory is used.

M+(a/r) := M+({inf -> a/r}) = sum_k (q_k : (-1)^(k-1) q_{k-1}) over convergents of a/r.
B_j = sum_{log_g a = j mod q} M+(a/r) over all a in (Z/r)^x;  H = sum_j binom((-j) mod q, 2) B_j.
"""
import json, sys
import numpy as np
from numba import njit


def load_table(path):
    d = json.load(open(path))
    N = d["N"]
    ps = np.array(d.get("primes", [N]), dtype=np.int64)
    T2 = np.array([int(round(2 * v)) for v in d["table"]], dtype=np.int64)
    pmax = int(ps.max())
    inv = np.zeros((len(ps), pmax), dtype=np.int64)
    for i, p in enumerate(ps):
        for x in range(1, p):
            inv[i, x] = pow(x, -1, int(p))
    assert len(T2) == int(np.prod(ps + 1))
    return ps, T2, inv


@njit(cache=True)
def _idx(c, d, ps, inv):
    k = 0
    for i in range(ps.shape[0]):
        p = ps[i]
        cp = c % p
        dp = d % p
        if cp == 0:
            t = p
        else:
            t = (dp * inv[i, cp]) % p
        k = k * (p + 1) + t
    return k


@njit(cache=True)
def _mplus2(a, r, ps, T2, inv):
    qkm1 = 0
    qk = 1
    k = 0
    s = T2[_idx(1, 0, ps, inv)]
    x = r
    y = a
    while y != 0:
        t = x // y
        rem = x % y
        qn = t * qk + qkm1
        qkm1 = qk
        qk = qn
        k += 1
        if k % 2 == 1:
            s += T2[_idx(qk, qkm1, ps, inv)]
        else:
            s += T2[_idx(qk, -qkm1, ps, inv)]
        x = y
        y = rem
    return s


@njit(cache=True)
def _bins2(q, r, g, ps, T2, inv, sym):
    B2 = np.zeros(q, dtype=np.int64)
    half = (r - 1) // 2
    a = 1
    for k in range(half):
        if sym:
            B2[k % q] += 2 * _mplus2(a, r, ps, T2, inv)
        else:
            B2[k % q] += _mplus2(a, r, ps, T2, inv) + _mplus2(r - a, r, ps, T2, inv)
        a = (a * g) % r
    return B2


@njit(cache=True)
def mplus2_single(a, r, ps, T2, inv):
    return _mplus2(a, r, ps, T2, inv)


def ray_bins(q, r, g, ps, T2, inv, sym=True):
    assert (r - 1) % (2 * q) == 0
    B2 = _bins2(q, r, g, ps, T2, inv, sym)
    assert all(int(x) % 2 == 0 for x in B2), "odd doubled bin"
    B = [int(x) // 2 for x in B2]
    H = sum(B[j] * (((q - j) % q) * (((q - j) % q) - 1) // 2) for j in range(q))
    return H, B


if __name__ == "__main__":
    ps, T2, inv = load_table(sys.argv[1])
    xs = list(map(int, sys.argv[2:]))
    for i in range(0, len(xs), 3):
        q, r, g = xs[i:i + 3]
        H, B = ray_bins(q, r, g, ps, T2, inv)
        print(q, r, g, H, H % q, B)
