"""Fast exact plus modular symbols of 389a1 by the Manin continued-fraction trick (numba).

{oo -> a/n} = sum_{k=0}^{m} g_k{0 -> oo}, where p_k/q_k are the convergents of a/n,
(p_{-1},q_{-1}) = (1,0), and g_k = [p_k, s p_{k-1}; q_k, s q_{k-1}] with s = (-1)^{k-1} so that
det g_k = 1. Each term is the Manin-table value at the class (q_k : s q_{k-1}) of P^1(Z/389).
Only the continuant denominators modulo 389 are needed.

New code (Claude, 2026-12-01); the 390-entry table is exported by manin_table.gp from PARI.
"""
import os, re
import numpy as np
from numba import njit, prange

N = 389
HERE = os.path.dirname(os.path.abspath(__file__))


def load_table(path=os.path.join(HERE, "manin_table.txt")):
    txt = open(path).read()
    m = re.search(r"TABLE \[(.*)\]", txt)
    vals = [int(x) for x in m.group(1).split(",")]
    assert len(vals) == N + 1
    assert "denominators [1]" in txt
    return np.array(vals, dtype=np.int64)


def inverse_table():
    inv = np.zeros(N, dtype=np.int64)
    for d in range(1, N):
        inv[d] = pow(d, -1, N)
    return inv


@njit(cache=True, inline="always")
def msym(a, n, phi, inv):
    """Exact plus symbol {oo -> a/n} for 0 < a < n, gcd(a, n) = 1."""
    num = a
    den = n
    qm1 = 0  # q_{k-1} mod N
    qm2 = 1  # q_{k-2} mod N
    k = 0
    tot = 0
    while True:
        c = num // den
        rem = num - c * den
        qk = ((c % N) * qm1 + qm2) % N
        if k % 2 == 1:
            d = qm1
        else:
            d = (N - qm1) % N
        if d == 0:
            tot += phi[N]
        else:
            tot += phi[(qk * inv[d]) % N]
        if rem == 0:
            break
        num = den
        den = rem
        qm2 = qm1
        qm1 = qk
        k += 1
    return tot


@njit(cache=True)
def msym_many(avec, nvec, phi, inv):
    out = np.empty(avec.shape[0], dtype=np.int64)
    for i in range(avec.shape[0]):
        out[i] = msym(avec[i], nvec[i], phi, inv)
    return out


@njit(parallel=True, cache=True)
def kurihara_bins(n, l1, l2, t1, t2, q, phi, inv, nchunks):
    """B[i, j] = sum over a in (Z/n)^x with log_{g1}(a) = i, log_{g2}(a) = j (mod q) of {oo -> a/n}^+.
    t1[x], t2[x] are the discrete logs mod q of x modulo l1, l2 (t[0] unused)."""
    B = np.zeros((nchunks, q, q), dtype=np.int64)
    step = (n - 1 + nchunks - 1) // nchunks
    for t in prange(nchunks):
        lo = 1 + t * step
        hi = min(n, lo + step)
        for a in range(lo, hi):
            x1 = a % l1
            x2 = a % l2
            if x1 == 0 or x2 == 0:
                continue
            B[t, t1[x1], t2[x2]] += msym(a, n, phi, inv)
    return B.sum(axis=0)


@njit(parallel=True, cache=True)
def witness_bins(r, g, q, starts, kstep, kend, phi, inv):
    """Bins over the exponent: S[j] = sum_{k in [0, kend), (-k mod q) = j} {oo -> g^k/r}^+.
    Chunk t covers k in [t*kstep, min((t+1)*kstep, kend)) starting from a = starts[t] = g^(t*kstep)."""
    nchunks = starts.shape[0]
    S = np.zeros((nchunks, q), dtype=np.int64)
    for t in prange(nchunks):
        k0 = t * kstep
        k1 = min(k0 + kstep, kend)
        a = starts[t]
        j = (q - (k0 % q)) % q
        for k in range(k0, k1):
            S[t, j] += msym(a, r, phi, inv)
            a = (a * g) % r
            j -= 1
            if j < 0:
                j += q
    return S


def witness(r, g, q, phi, inv, nchunks=4096, half=True):
    """Exact bins of the tame quadratic moment h_r (inverse-generator convention).
    With half=True only k < (r-1)/2 is summed (a and -a = a*g^((r-1)/2) have equal plus symbols
    and congruent exponents mod q since q | (r-1)/2), and the bins are doubled."""
    kend = (r - 1) // 2 if half else r - 1
    kstep = (kend + nchunks - 1) // nchunks
    starts = np.array([pow(g, t * kstep, r) for t in range(nchunks)], dtype=np.int64)
    S = witness_bins(r, g, q, starts, kstep, kend, phi, inv).sum(axis=0)
    if half:
        S = 2 * S
    return [int(x) for x in S]


@njit(cache=True, inline="always")
def msym_f(a, n, phi, inv):
    """Same as msym, with the Euclidean quotient estimated in double precision and corrected
    exactly in integers (valid for n < 2^53; every step still has 0 <= rem < den)."""
    num = a
    den = n
    qm1 = 0
    qm2 = 1
    k = 0
    tot = 0
    while True:
        c = np.int64(np.float64(num) / np.float64(den))
        rem = num - c * den
        while rem < 0:
            c -= 1
            rem += den
        while rem >= den:
            c += 1
            rem -= den
        qk = ((c % N) * qm1 + qm2) % N
        if k % 2 == 1:
            d = qm1
        else:
            d = (N - qm1) % N
        if d == 0:
            tot += phi[N]
        else:
            tot += phi[(qk * inv[d]) % N]
        if rem == 0:
            break
        num = den
        den = rem
        qm2 = qm1
        qm1 = qk
        k += 1
    return tot


@njit(parallel=True, cache=True)
def witness_bins_fricke(r, g, q, m, c, A, s0, s1, starts, sstep, phi, inv):
    """Fricke-reduced exponent sum over k in Z/m, m = (r-1)/2. The plus symbol satisfies
    M(g^k/r) = M(g^(c-k)/r) with c = (r-1)/2 - log_g(389) (mod m), so each representative
    k = A + s (s in [s0, s1)) contributes to the bins of k and of its partner c - k.
    Chunk t starts at s = s0 + t*sstep with a = starts[t] = g^(A + s)."""
    nchunks = starts.shape[0]
    S = np.zeros((nchunks, q), dtype=np.int64)
    cq = c % q
    for t in prange(nchunks):
        sa = s0 + t * sstep
        sb = min(sa + sstep, s1)
        a = starts[t]
        k = (A + sa) % m
        j = (q - (k % q)) % q          # bin of k: -k mod q
        jp = (q - ((cq - k % q) % q)) % q  # bin of partner c - k
        for s in range(sa, sb):
            v = msym_f(a, r, phi, inv)
            S[t, j] += v
            S[t, jp] += v
            a = (a * g) % r
            j -= 1
            if j < 0:
                j += q
            jp += 1
            if jp == q:
                jp = 0
    return S


def witness_fricke(r, g, q, logg389, phi, inv, nchunks=8192):
    """Full-group bins via plus symmetry (factor 2) and the Fricke reflection (orbits of size 2)."""
    m = (r - 1) // 2
    assert m % q == 0
    c = (m - logg389) % m
    fixed = []
    if c % 2 == 1 or m % 2 == 1:
        if c % 2 == 0:
            c += m                      # m odd: make c odd (c < 2m, same class mod m and mod q)
        A = (c + 1) // 2                # partner of A+s is A-1-s
        s0, s1 = 0, m // 2
        if m % 2 == 1:
            fixed.append((A + (m - 1) // 2) % m)
    else:
        A = c // 2                      # partner of A+s is A-s; fixed points s = 0, m/2
        s0, s1 = 1, m // 2
        fixed += [A % m, (A + m // 2) % m]
    sstep = (s1 - s0 + nchunks - 1) // nchunks
    starts = np.array([pow(g, A + s0 + t * sstep, r) for t in range(nchunks)], dtype=np.int64)
    S = witness_bins_fricke(r, g, q, m, c % m, A, s0, s1, starts, sstep, phi, inv).sum(axis=0)
    S = [int(x) for x in S]
    for k in fixed:
        a = pow(g, k, r)
        S[(-k) % q] += int(msym(a, r, phi, inv))
    return [2 * x for x in S], dict(m=m, c=c % m, A=A, s0=s0, s1=s1, fixed=fixed)


def moments(S, q):
    """Constant, linear and quadratic moments sum binom(j, e) S_j mod q, j in [0, q-1]."""
    m0 = sum(S) % q
    m1 = sum(j * s for j, s in enumerate(S)) % q
    m2 = sum((j * (j - 1) // 2) * s for j, s in enumerate(S)) % q
    return m0, m1, m2
