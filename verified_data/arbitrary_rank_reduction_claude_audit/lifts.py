"""Short SL2(Z) lifts for every class of P^1(Z/N), N = 2*117223, by Gauss-reduced lattices.

For a class (c0:d0) the integer lifts are the Z^2-primitive vectors of
Lambda = {(c,d) : c*d0 - d*c0 = 0 mod N} (N squarefree). We Gauss-reduce a basis of
Lambda and search small combinations for the primitive vector of least sup norm.
Independent of Codex's short-edge search (which works mod 117223 and uses W_2).
"""
import numpy as np

L = 117223
N = 2 * L
NCLS = 3 * (L + 1)
INV_L = np.zeros(L, dtype=np.int64)
INV_L[1:] = [pow(i, -1, L) for i in range(1, L)]


def cls(c, d):
    """Index in P^1(Z/2) x P^1(Z/L): (0:1)->0, (1:1)->1, (1:0)->2 times (L+1), plus z or L."""
    c = np.asarray(c, np.int64); d = np.asarray(d, np.int64)
    c2, d2 = c % 2, d % 2
    i2 = np.where(d2 == 1, c2, 2)
    cl, dl = c % L, d % L
    iL = np.where(dl != 0, (cl * INV_L[dl]) % L, L)
    return i2 * (L + 1) + iL


def egcd(x, y):
    if y == 0:
        return (x, 1, 0) if x >= 0 else (-x, -1, 0)
    g, s, t = egcd(y, x % y)
    return g, t, s - (x // y) * t


def representatives():
    """A representative (c0, d0) in Z for every class index, by CRT."""
    idx = np.arange(NCLS, dtype=np.int64)
    i2, iL = idx // (L + 1), idx % (L + 1)
    c2 = np.where(i2 == 2, 1, i2); d2 = np.where(i2 == 2, 0, 1)
    cL = np.where(iL == L, 1, iL); dL = np.where(iL == L, 0, 1)
    # CRT mod 2 and mod L: x = xL + L*((x2 - xL) mod 2)
    crt = lambda x2, xL: xL + L * ((x2 - xL) % 2)
    return crt(c2, cL), crt(d2, dL)


def cost(m):
    """Fourier cost of a cusp with denominator m: m*sqrt(Q), Q = N/gcd(m,N) (Atkin-Lehner W_Q)."""
    m = np.abs(np.asarray(m, np.int64))
    q = N // np.gcd(np.maximum(m, 1), N)
    return np.where(m == 0, 0, np.ceil(m * np.sqrt(q))).astype(np.int64)


def short_lifts(span=8):
    c0, d0 = representatives()
    n = len(c0)
    u = np.zeros((n, 2), np.int64); v = np.zeros((n, 2), np.int64)
    for i in range(n):
        a, b = int(c0[i]), int(d0[i])
        # Lambda = Z(a,b) + N Z^2 has index N. Its d-projection is gZ, g = gcd(b,N);
        # with s*b + t*N = g the vectors (s*a, g) and (N/g, 0) form a basis.
        g, s, _ = egcd(b, N)
        u[i] = (s * a, g); v[i] = (N // g, 0)
    # vectorised Gauss reduction
    for _ in range(200):
        nu = (u * u).sum(1); nv = (v * v).sum(1)
        swap = nv < nu
        u[swap], v[swap] = v[swap].copy(), u[swap].copy()
        nu = (u * u).sum(1)
        q = np.rint(((u * v).sum(1)) / nu).astype(np.int64)
        if not q.any():
            break
        v -= q[:, None] * u
    best = np.full(n, 10**12, np.int64); bc = np.zeros(n, np.int64); bd = np.zeros(n, np.int64)
    for i in range(-span, span + 1):
        for j in range(-span, span + 1):
            c = i * u[:, 0] + j * v[:, 0]; d = i * u[:, 1] + j * v[:, 1]
            flip = (d < 0) | ((d == 0) & (c < 0))
            c = np.where(flip, -c, c); d = np.where(flip, -d, d)
            ok = (np.gcd(c, d) == 1)
            size = np.maximum(cost(c), cost(d))
            better = ok & (size < best)
            best = np.where(better, size, best); bc = np.where(better, c, bc); bd = np.where(better, d, bd)
    assert (best < 10**12).all(), "some class has no primitive lift in the search window"
    assert (cls(bc, bd) == np.arange(n)).all(), "lift lands in wrong class"
    return bc, bd


if __name__ == "__main__":
    c, d = short_lifts()
    s = np.maximum(cost(c), cost(d))
    print("classes", len(c), "max cost", s.max(), "quantiles", np.percentile(s, [50, 90, 99, 99.9, 100]))
    dens = np.unique(np.concatenate([np.abs(c), d]))
    dens = dens[dens > 0]
    print("distinct denominators", len(dens), "max", dens.max(), "total cost", int(cost(dens).sum()))
    np.savez_compressed("C:/Users/BanyAI/AppData/Local/Temp/claude/s/780902897901/scratchpad/lifts.npz", c=c, d=d)
