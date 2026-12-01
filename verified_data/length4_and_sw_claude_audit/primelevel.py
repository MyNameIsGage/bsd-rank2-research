"""Exact plus modular symbols at a prime level N from an integral Manin table (Claude, 2026-12-01; new code).

The table phi has one signed byte per t in Z/N. P^1(Z/N) = {(t:1)} u {(1:0)} for N prime. The index convention
(which normalization of (c:d) the byte t refers to) and the global sign are calibrated against archived controls;
the value of the class (1:0) is the symbol of {oo -> 0}, which is zero at even analytic rank >= 2.

{oo -> a/n} = sum_k phi(q_k : s_k q_{k-1}) over the continued-fraction convergents of a/n (as in mslib.py).
mode 0: index = c * d^-1 (class (c:d) = (t:1));  mode 1: index = d * c^-1 (class (c:d) = (1:t)).
"""
import numpy as np
from numba import njit, prange


@njit(cache=True)
def inverse_table(N):
    inv = np.zeros(N, dtype=np.uint32)
    inv[1] = 1
    for i in range(2, N):
        inv[i] = (N - ((N // i) * np.int64(inv[N % i])) % N) % N
    return inv


@njit(cache=True, inline="always")
def cls(c, d, N, inv, mode):
    if mode == 0:
        if d == 0:
            return -1
        return (c * np.int64(inv[d])) % N
    else:
        if c == 0:
            return -1
        return (d * np.int64(inv[c])) % N


@njit(cache=True)
def msym(a, n, phi, N, inv, mode):
    num = a
    den = n
    qm1 = 0
    qm2 = 1
    k = 0
    tot = 0
    while True:
        c = num // den
        rem = num - c * den
        qk = ((c % N) * qm1 + qm2) % N
        d = qm1 if k % 2 == 1 else (N - qm1) % N
        t = cls(qk, d, N, inv, mode)
        if t >= 0:
            tot += phi[t]
        if rem == 0:
            break
        num = den
        den = rem
        qm2 = qm1
        qm1 = qk
        k += 1
    return tot


@njit(parallel=True, cache=True)
def kurihara_bins(n, primes, logtabs, offsets, q, phi, N, inv, mode, nchunks):
    """B[j_1..j_s] (flattened base q) = sum over units a mod n of {oo -> a/n}^+, binned by the logs mod q
    of a at each prime. logtabs is the concatenation of per-prime log tables (log mod q of x mod l, x in [0,l))."""
    s = primes.shape[0]
    size = q ** s
    B = np.zeros((nchunks, size), dtype=np.int64)
    step = (n - 1 + nchunks - 1) // nchunks
    for t in prange(nchunks):
        lo = 1 + t * step
        hi = min(n, lo + step)
        for a in range(lo, hi):
            idx = 0
            ok = True
            for i in range(s):
                x = a % primes[i]
                if x == 0:
                    ok = False
                    break
                idx = idx * q + logtabs[offsets[i] + x]
            if not ok:
                continue
            B[t, idx] += msym(a, n, phi, N, inv, mode)
    return B.sum(axis=0)


def logtab(l, g, q):
    t = np.zeros(l, dtype=np.int64)
    a = 1
    for k in range(l - 1):
        t[a] = k % q
        a = a * g % l
    return t


def bins(n_primes, gens, q, phi, N, inv, mode, nchunks=256):
    primes = np.array(n_primes, dtype=np.int64)
    tabs = [logtab(l, g, q) for l, g in zip(n_primes, gens)]
    offsets = np.cumsum([0] + [len(t) for t in tabs[:-1]]).astype(np.int64)
    n = int(np.prod(primes))
    B = kurihara_bins(n, primes, np.concatenate(tabs), offsets, q, phi, N, inv, mode, nchunks)
    return B


def moment(B, q, s):
    """D = sum_j B[j] * prod_i j_i (integer) with logs in [0, q-1]."""
    D = 0
    for idx in range(q ** s):
        js, x = [], idx
        for _ in range(s):
            js.append(x % q); x //= q
        p = 1
        for j in js:
            p *= j
        D += p * int(B[idx])
    return D
