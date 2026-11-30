"""Independent ray-bin evaluator (implementation B): own Manin table (manin_numeric.py)
plus own continued-fraction path sum, compiled with numba.  Nothing from verified_data/
is imported.  Same algorithm as hsum.c (kept for reference; no C toolchain with headers
was available on this machine).

M+(a/r) := M+({inf -> a/r}) = sum over convergents p_k/q_k of a/r (k = 0..n, with
p_{-1}/q_{-1} = 1/0) of the Manin symbol (q_k : (-1)^(k-1) q_{k-1}).
Bins: B_j = sum over a in (Z/r)^x with log_g(a) = j mod q of M+(a/r) (both signs).
H = sum_j binom((-j) mod q, 2) * B_j ;  h = H mod q.

Usage as module: load_table(json) -> (N, T2, inv);  ray_bins(q, r, g, N, T2, inv)
CLI: python hsum.py TABLE.json q r g [q r g ...]
"""
import json, sys
import numpy as np
from numba import njit


def load_table(path):
    d = json.load(open(path))
    N = d["N"]
    T2 = np.array([int(round(2 * v)) for v in d["table"]], dtype=np.int64)
    inv = np.zeros(N, dtype=np.int64)
    for i in range(1, N):
        inv[i] = pow(i, -1, N)
    return N, T2, inv


@njit(cache=True)
def _msym2(c, d, N, T2, inv):
    cm = c % N
    dm = d % N
    if cm == 0:
        return T2[N]
    return T2[(dm * inv[cm]) % N]


@njit(cache=True)
def _mplus2(a, r, N, T2, inv):
    qkm1 = 0
    qk = 1
    k = 0
    s = _msym2(1, 0, N, T2, inv)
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
            s += _msym2(qk, qkm1, N, T2, inv)
        else:
            s += _msym2(qk, -qkm1, N, T2, inv)
        x = y
        y = rem
    return s


@njit(cache=True)
def _bins2(q, r, g, N, T2, inv, sym):
    B2 = np.zeros(q, dtype=np.int64)
    half = (r - 1) // 2
    a = 1
    for k in range(half):
        if sym:
            B2[k % q] += 2 * _mplus2(a, r, N, T2, inv)  # plus symbol: M+(-a/r) = M+(a/r)
        else:
            B2[k % q] += _mplus2(a, r, N, T2, inv) + _mplus2(r - a, r, N, T2, inv)
        a = (a * g) % r
    return B2


@njit(cache=True)
def mplus2_single(a, r, N, T2, inv):
    return _mplus2(a, r, N, T2, inv)


def ray_bins(q, r, g, N, T2, inv, sym=True):
    assert (r - 1) % (2 * q) == 0
    B2 = _bins2(q, r, g, N, T2, inv, sym)
    assert all(int(x) % 2 == 0 for x in B2), "odd doubled bin"
    B = [int(x) // 2 for x in B2]
    H = sum(B[j] * (((q - j) % q) * (((q - j) % q) - 1) // 2) for j in range(q))
    return H, B


if __name__ == "__main__":
    N, T2, inv = load_table(sys.argv[1])
    xs = list(map(int, sys.argv[2:]))
    for i in range(0, len(xs), 3):
        q, r, g = xs[i:i + 3]
        H, B = ray_bins(q, r, g, N, T2, inv)
        print(q, r, g, H, H % q, B)
