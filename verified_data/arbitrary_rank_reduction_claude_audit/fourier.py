"""Independent Fourier evaluator of plus modular symbols of 234446a1 (Claude audit).

s(r) = Re(lambda(r)) / Omega^+,  lambda(r) = 2*pi*i * int_{i oo}^{r} f(z) dz,
Omega^+ = least positive real period (PARI E.omega[1]); the lattice is rectangular.

For a/m in lowest terms let Q = N / gcd(m, N) and use the Atkin-Lehner matrix
tau = [Q a, y; Q' m, Q w] of W_Q (Q a w - m y = 1), which sends oo to a/m and
-w/m + iY to a/m + i/(Q m^2 Y).  With Y = 1/(m sqrt Q) and F(z) = sum a_n/n e(nz):
    lambda(a/m) = F(a/m + iY) - w_Q F(a''/m + iY),   a'' = -(Q a)^{-1} mod m.
All residues a mod m are done at once by bucketing n mod m and one inverse FFT.
Truncation: n <= K m sqrt(Q), tail ~ e^{-2 pi K}.  No PARI modular-symbol code is used;
PARI supplies only a_n (ellan) and Omega^+.
"""
import numpy as np
from math import gcd, sqrt, pi, ceil

L = 117223
N = 2 * L
OMEGA = 1.48633592363166776800088865040          # E.omega[1], PARI 2.19.1
W = {N: -1, L: -1, 2: +1, 1: +1}                 # w_N = -root number, w_l = -a_l (l || N)
K = 4.0
_AN = None


def an_over_n(nmax):
    global _AN
    if _AN is None:
        a = np.load("C:/Users/BanyAI/AppData/Local/Temp/claude/s/780902897901/scratchpad/an.npy")
        _AN = a.astype(np.float64) / np.arange(1, len(a) + 1, dtype=np.float64)
    if nmax > len(_AN):
        raise ValueError(f"need {nmax} coefficients, have {len(_AN)}")
    return _AN[:nmax]


def raw_values(m):
    """Return (real lambda(a/m)/Omega^+ for a = 0..m-1 as floats). Entries with gcd(a,m) > 1
    are meaningless and set to nan."""
    Q = N // gcd(m, N)
    Y = 1.0 / (m * sqrt(Q))
    nmax = int(ceil(K / Y))
    n = np.arange(1, nmax + 1, dtype=np.float64)
    w = an_over_n(nmax) * np.exp(-2 * pi * Y * n)
    B = np.bincount((np.arange(1, nmax + 1) % m), weights=w, minlength=m)
    G = (m * np.fft.ifft(B)).real if m > 1 else np.array([B.sum()])
    out = np.full(m, np.nan)
    for a in range(m):
        if gcd(a, m) != 1:
            continue
        a2 = (-pow(Q * a, -1, m)) % m if m > 1 else 0
        out[a] = (G[a] - W[Q] * G[a2]) / OMEGA
    return out


def values(m, tol=0.02):
    """Integer plus symbols s(a/m) for all a mod m coprime to m; returns (ints, max residual)."""
    x = raw_values(m)
    ok = ~np.isnan(x)
    r = np.rint(x[ok])
    res = float(np.max(np.abs(x[ok] - r))) if ok.any() else 0.0
    if res > tol:
        raise ValueError(f"m={m}: residual {res} exceeds {tol}")
    out = np.zeros(m, np.int64)
    out[ok] = r.astype(np.int64)
    return out, res


if __name__ == "__main__":
    for m in (1, 3, 7, 9, 27):
        v, res = values(m)
        print(m, v.tolist() if m < 30 else "", f"res={res:.2e}")
    s27, _ = values(27); s9, _ = values(9); s3, _ = values(3)
    print("[1/27]+ =", s27[1], " [1/7]+ =", values(7)[0][1])
    print("T3 at 1/9:", s27[1] + s27[10] + s27[19] + s3[1], "vs a3*s(1/9) =", -3 * s9[1])
