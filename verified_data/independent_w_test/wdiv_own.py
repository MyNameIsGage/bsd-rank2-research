"""Method B for w_r (and an independent eligibility test), pure Python, no PARI.
Written from scratch for the independent w-test; nothing from verified_data/ is used.

* Division polynomials f_n over Z from the standard recurrences (psi_n = f_n for n odd,
  psi_n = psi_2 f_n for n even, psi_2^2 = 4x^3+b2x^2+2b4x+b6).
* For R in {P,Q}: F_R(X) = phi_q(X) - x_R psi_q(X)^2 mod r (degree q^2).  A root is found
  by distinct-degree / equal-degree (Cantor-Zassenhaus) factorization over F_r: a root in
  F_r if one exists, otherwise an irreducible factor m(t) of degree q, giving F_{r^q} =
  F_r[t]/(m).  y from Tonelli-Shanks in that field; sign fixed so that [q]R' = R.
* u_R = Frob(R') - R' with Frob = coordinatewise r-th power; checked to lie in E(F_r)[q].
* Weil pairing by an own Miller loop: e_q(S,T) = (-1)^q f_{q,S}(T) / f_{q,T}(S)
  (inverse/sign conventions only change w -> -w; w^2 is what is compared).
* w = log_zeta e, zeta = g^((r-1)/q), g = least primitive root (own trial-division factoring).
* Eligibility (independent of PARI): f_q splits into linear factors over F_r (all x-coordinates
  of E[q] rational) and one q-torsion point has rational y  <=>  Frob = I on E[q].

Usage: python wdiv_own.py ROWS.csv --curve a1..a6 --P x y --Q x y --q 7 --out OUT.csv [--only ...]
"""
import argparse, csv, json, random, sys
from fractions import Fraction
from multiprocessing import Pool

# ---------------- polynomials over Z and F_r (lists, low degree first) ----------------

def ptrim(a):
    while a and a[-1] == 0:
        a.pop()
    return a

def padd(a, b, m=None):
    n = max(len(a), len(b)); out = [0] * n
    for i, x in enumerate(a): out[i] += x
    for i, x in enumerate(b): out[i] += x
    if m: out = [x % m for x in out]
    return ptrim(out)

def psub(a, b, m=None):
    return padd(a, [-x for x in b], m)

def pmul(a, b, m=None):
    if not a or not b: return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b):
            out[i + j] += x * y
    if m: out = [x % m for x in out]
    return ptrim(out)

def pscale(a, c, m=None):
    out = [x * c for x in a]
    if m: out = [x % m for x in out]
    return ptrim(out)

def pdivmod(a, b, m):
    a = [x % m for x in a]; ptrim(a)
    inv = pow(b[-1], -1, m); db = len(b) - 1
    q = [0] * max(0, len(a) - db)
    while len(a) - 1 >= db and a:
        c = a[-1] * inv % m; k = len(a) - 1 - db
        q[k] = c
        for i, y in enumerate(b):
            a[k + i] = (a[k + i] - c * y) % m
        ptrim(a)
    return ptrim(q), a

def pmod(a, b, m):
    return pdivmod(a, b, m)[1]

def pgcd(a, b, m):
    a = [x % m for x in a]; b = [x % m for x in b]; ptrim(a); ptrim(b)
    while b:
        a, b = b, pmod(a, b, m)
    if a:
        inv = pow(a[-1], -1, m); a = [x * inv % m for x in a]
    return a

def ppowmod(base, e, f, m):
    result = [1]; base = pmod(base, f, m)
    while e:
        if e & 1: result = pmod(pmul(result, base, m), f, m)
        e >>= 1
        if e: base = pmod(pmul(base, base, m), f, m)
    return result

# ---------------- division polynomials over Z ----------------

def divpolys(ainv, n):
    a1, a2, a3, a4, a6 = ainv
    b2 = a1 * a1 + 4 * a2; b4 = 2 * a4 + a1 * a3; b6 = a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    F = [b6, 2 * b4, b2, 4]
    F2 = pmul(F, F)
    f = {0: [], 1: [1], 2: [1], 3: [b8, 3 * b6, 3 * b4, b2, 3],
         4: [b4 * b8 - b6 * b6, b2 * b8 - b4 * b6, 10 * b8, 10 * b6, 5 * b4, b2, 2]}
    def get(k):
        if k in f: return f[k]
        m = k // 2
        if k % 2 == 1:
            A = pmul(get(m + 2), pmul(get(m), pmul(get(m), get(m))))
            B = pmul(get(m - 1), pmul(get(m + 1), pmul(get(m + 1), get(m + 1))))
            f[k] = psub(pmul(F2, A), B) if m % 2 == 0 else psub(A, pmul(F2, B))
        else:
            A = pmul(get(m + 2), pmul(get(m - 1), get(m - 1)))
            B = pmul(get(m - 2), pmul(get(m + 1), get(m + 1)))
            f[k] = pmul(get(m), psub(A, B))
        return f[k]
    for k in range(n + 2):
        get(k)
    return f, F

def phi_psi2(ainv, n):
    """[phi_n, psi_n^2] as integer polynomials in x, n odd"""
    f, F = divpolys(ainv, n)
    assert n % 2 == 1
    psi2 = pmul(f[n], f[n])
    phi = psub(pmul([0, 1], psi2), pmul(F, pmul(f[n + 1], f[n - 1])))
    return phi, psi2, f[n]

# ---------------- finite fields F_r and F_r[t]/(m) ----------------

class Field:
    def __init__(self, r, mpoly=None):
        self.r = r; self.m = mpoly; self.k = 1 if mpoly is None else len(mpoly) - 1
        self.order = r ** self.k
    def c(self, x):  # embed integer / Fraction
        if isinstance(x, Fraction):
            x = x.numerator * pow(x.denominator, -1, self.r)
        x %= self.r
        return x if self.k == 1 else ptrim([x])
    def add(self, a, b): return (a + b) % self.r if self.k == 1 else padd(a, b, self.r)
    def sub(self, a, b): return (a - b) % self.r if self.k == 1 else psub(a, b, self.r)
    def neg(self, a): return (-a) % self.r if self.k == 1 else pscale(a, -1, self.r)
    def mul(self, a, b): return a * b % self.r if self.k == 1 else pmod(pmul(a, b, self.r), self.m, self.r)
    def pow(self, a, e):
        if self.k == 1: return pow(a, e, self.r)
        res = [1]
        while e:
            if e & 1: res = self.mul(res, a)
            e >>= 1
            if e: a = self.mul(a, a)
        return res
    def inv(self, a):
        assert not self.iszero(a)
        return pow(a, -1, self.r) if self.k == 1 else self.pow(a, self.order - 2)
    def iszero(self, a): return a == 0 if self.k == 1 else not a
    def eq(self, a, b): return self.iszero(self.sub(a, b))
    def one(self): return 1 if self.k == 1 else [1]
    def zero(self): return 0 if self.k == 1 else []
    def rand(self):
        return random.randrange(self.r) if self.k == 1 else ptrim([random.randrange(self.r) for _ in range(self.k)])
    def is_base(self, a): return True if self.k == 1 else len(a) <= 1
    def base_int(self, a): return a if self.k == 1 else (a[0] if a else 0)
    def sqrt(self, a):
        if self.iszero(a): return self.zero()
        Qo = self.order - 1
        if not self.eq(self.pow(a, Qo // 2), self.one()): return None
        S = 0
        while Qo % 2 == 0: Qo //= 2; S += 1
        while True:
            z = self.rand()
            if not self.iszero(z) and not self.eq(self.pow(z, (self.order - 1) // 2), self.one()): break
        M, c, t, R = S, self.pow(z, Qo), self.pow(a, Qo), self.pow(a, (Qo + 1) // 2)
        while not self.eq(t, self.one()):
            i, tt = 0, t
            while not self.eq(tt, self.one()): tt = self.mul(tt, tt); i += 1
            b = c
            for _ in range(M - i - 1): b = self.mul(b, b)
            M, c = i, self.mul(b, b); t = self.mul(t, c); R = self.mul(R, b)
        return R

# ---------------- elliptic curve arithmetic ----------------

class Curve:
    def __init__(self, ainv, K):
        self.K = K; self.a = [K.c(x) for x in ainv]
    def on(self, P):
        if P is None: return True
        K, (a1, a2, a3, a4, a6) = self.K, self.a
        x, y = P
        lhs = K.add(K.mul(y, y), K.mul(K.add(K.mul(a1, x), a3), y))
        rhs = K.add(K.add(K.mul(K.mul(x, x), x), K.mul(a2, K.mul(x, x))), K.add(K.mul(a4, x), a6))
        return K.eq(lhs, rhs)
    def neg(self, P):
        if P is None: return None
        K, (a1, a2, a3, a4, a6) = self.K, self.a
        x, y = P
        return (x, K.sub(K.neg(y), K.add(K.mul(a1, x), a3)))
    def eqp(self, P, Q):
        if P is None or Q is None: return P is None and Q is None
        return self.K.eq(P[0], Q[0]) and self.K.eq(P[1], Q[1])
    def slope(self, P, Q):
        """(lambda, vertical?) for the line through P,Q (tangent if equal)"""
        K, (a1, a2, a3, a4, a6) = self.K, self.a
        if K.eq(P[0], Q[0]):
            if not K.eq(P[1], Q[1]) or K.iszero(K.add(K.add(K.mul(K.c(2), P[1]), K.mul(a1, P[0])), a3)):
                return None
            x, y = P
            num = K.sub(K.add(K.add(K.mul(K.c(3), K.mul(x, x)), K.mul(K.mul(K.c(2), a2), x)), a4), K.mul(a1, y))
            den = K.add(K.add(K.mul(K.c(2), y), K.mul(a1, x)), a3)
            return K.mul(num, K.inv(den))
        return K.mul(K.sub(Q[1], P[1]), K.inv(K.sub(Q[0], P[0])))
    def add(self, P, Q):
        if P is None: return Q
        if Q is None: return P
        K, (a1, a2, a3, a4, a6) = self.K, self.a
        lam = self.slope(P, Q)
        if lam is None: return None
        x3 = K.sub(K.sub(K.sub(K.add(K.mul(lam, lam), K.mul(a1, lam)), a2), P[0]), Q[0])
        y3 = K.sub(K.neg(K.add(K.mul(K.add(lam, a1), x3), K.sub(P[1], K.mul(lam, P[0])))), a3)
        return (x3, y3)
    def mulk(self, P, n):
        if n < 0: return self.mulk(self.neg(P), -n)
        R = None
        while n:
            if n & 1: R = self.add(R, P)
            n >>= 1
            if n: P = self.add(P, P)
        return R
    def miller(self, P, Q, n):
        """f_{n,P}(Q), div f = n(P) - n(O), Q not in <P>"""
        K = self.K
        f = K.one(); T = P
        for bit in bin(n)[3:]:
            f = K.mul(K.mul(f, f), self._line(T, T, Q))
            T = self.add(T, T)
            if bit == '1':
                f = K.mul(f, self._line(T, P, Q))
                T = self.add(T, P)
        return f
    def _line(self, T, P, Q):
        """l_{T,P}(Q) / v_{T+P}(Q)"""
        K = self.K
        lam = self.slope(T, P)
        if lam is None:  # vertical: T = -P
            return K.sub(Q[0], T[0])
        l = K.sub(K.sub(Q[1], T[1]), K.mul(lam, K.sub(Q[0], T[0])))
        S = self.add(T, P)
        return K.mul(l, K.inv(K.sub(Q[0], S[0])))
    def weil(self, P, Q, n):
        K = self.K
        if P is None or Q is None: return K.one()
        for j in range(n):
            if self.eqp(self.mulk(P, j), Q): return K.one()
        num = self.miller(P, Q, n); den = self.miller(Q, P, n)
        e = K.mul(num, K.inv(den))
        return K.neg(e) if n % 2 else e

# ---------------- root finding over F_r ----------------

def root_or_factor(Fpol, r, q):
    """return ('lin', x0) with x0 in F_r, or ('deg', m) with m an irreducible factor of degree q"""
    X = [0, 1]
    Xr = ppowmod(X, r, Fpol, r)
    g1 = pgcd(psub(Xr, X, r), Fpol, r)
    if len(g1) - 1 >= 1:
        h = g1
        while len(h) - 1 > 1:
            a = random.randrange(r)
            t = ppowmod([a, 1], (r - 1) // 2, h, r)
            d = pgcd(psub(t, [1], r), h, r)
            if 1 <= len(d) - 1 < len(h) - 1:
                h = d if len(d) <= len(h) - len(d) + 1 else pdivmod(h, d, r)[0]
        return 'lin', (-h[0]) * pow(h[1], -1, r) % r
    # all factors have degree q: check X^(r^q) = X mod F
    Y = X
    for _ in range(q): Y = ppowmod(Y, r, Fpol, r)
    assert pmod(psub(Y, X, r), Fpol, r) == [], "not a product of degree-q factors"
    h = Fpol
    e = (r ** q - 1) // 2
    while len(h) - 1 > q:
        a = [random.randrange(r) for _ in range(len(h) - 1)]
        t = ppowmod(a, e, h, r)
        d = pgcd(psub(t, [1], r), h, r)
        if 1 <= len(d) - 1 < len(h) - 1:
            other = pdivmod(h, d, r)[0]
            h = d if len(d) <= len(other) else other
    assert (len(h) - 1) == q
    inv = pow(h[-1], -1, r)
    return 'deg', [x * inv % r for x in h]

# ---------------- main computation ----------------

def least_primroot(r):
    m, fs, p = r - 1, [], 2
    while p * p <= m:
        if m % p == 0:
            fs.append(p)
            while m % p == 0: m //= p
        p += 1
    if m > 1: fs.append(m)
    g = 2
    while any(pow(g, (r - 1) // f, r) == 1 for f in fs): g += 1
    return g

def kummer_u(ainv, R, q, r, phi, psi2):
    Fpol = psub([c % r for c in phi], pscale(psi2, Field(r).c(R[0]), r), r)
    kind, val = root_or_factor(Fpol, r, q)
    K = Field(r) if kind == 'lin' else Field(r, val)
    x0 = K.c(val) if kind == 'lin' else [0, 1]
    E = Curve(ainv, K)
    a1, a2, a3, a4, a6 = E.a
    B = K.add(K.mul(a1, x0), a3)
    C = K.add(K.add(K.mul(K.mul(x0, x0), x0), K.mul(a2, K.mul(x0, x0))), K.add(K.mul(a4, x0), a6))
    D = K.add(K.mul(B, B), K.mul(K.c(4), C))
    s = K.sqrt(D); assert s is not None, "y not in field"
    y0 = K.mul(K.sub(s, B), K.inv(K.c(2)))
    Rp = (x0, y0); assert E.on(Rp)
    Rt = (K.c(R[0]), K.c(R[1]))
    if not E.eqp(E.mulk(Rp, q), Rt):
        Rp = E.neg(Rp); assert E.eqp(E.mulk(Rp, q), Rt), "division point failed"
    Fr = (K.pow(Rp[0], r), K.pow(Rp[1], r)); assert E.on(Fr)
    u = E.add(Fr, E.neg(Rp))
    if u is None: return None, K.k
    assert K.is_base(u[0]) and K.is_base(u[1]), "u not over F_r"
    return (K.base_int(u[0]), K.base_int(u[1])), K.k

def eligible_own(ainv, q, r, fq):
    """Frob = I on E[q]: all x-coords of E[q] rational and one point has rational y"""
    Fpol = [c % r for c in fq]; ptrim(Fpol)
    Xr = ppowmod([0, 1], r, Fpol, r)
    g = pgcd(psub(Xr, [0, 1], r), Fpol, r)
    if len(g) - 1 != len(Fpol) - 1: return False
    kind, x0 = root_or_factor(Fpol, r, q)
    K = Field(r); E = Curve(ainv, K); a1, a2, a3, a4, a6 = E.a
    B = (a1 * x0 + a3) % r; C = (x0 ** 3 + a2 * x0 * x0 + a4 * x0 + a6) % r
    return K.sqrt((B * B + 4 * C) % r) is not None

def row(args):
    ainv, P, Q, q, r = args
    random.seed(r)
    phi, psi2, fq = phi_psi2(ainv, q)
    g = least_primroot(r)
    zeta = pow(g, (r - 1) // q, r)
    elig = eligible_own(ainv, q, r, fq)
    uP, kP = kummer_u(ainv, P, q, r, phi, psi2)
    uQ, kQ = kummer_u(ainv, Q, q, r, phi, psi2)
    K = Field(r); E = Curve(ainv, K)
    for u in (uP, uQ):
        assert u is None or E.mulk(u, q) is None
    e = E.weil(uP, uQ, q)
    assert pow(e, q, r) == 1
    w = next(k for k in range(q) if pow(zeta, k, r) == e)
    # bilinearity spot check
    if uP is not None and uQ is not None and w:
        e2 = E.weil(uP, E.mulk(uQ, 2), q)
        assert e2 == e * e % r, "bilinearity"
    return dict(r=r, g=g, eligible_own=int(elig), w_own=w, w2_own=w * w % q,
                uP_own=json.dumps(list(uP) if uP else [0]), uQ_own=json.dumps(list(uQ) if uQ else [0]),
                field_degrees_own=json.dumps([kP, kQ]))

def check_divpoly(ainv, P, q):
    """x([q]P) = phi/psi^2 at a rational point, exact rationals, own group law"""
    phi, psi2, _ = phi_psi2(ainv, q)
    # rational arithmetic via Fractions
    class QF:
        def c(s, x): return Fraction(x)
        def add(s, a, b): return a + b
        def sub(s, a, b): return a - b
        def neg(s, a): return -a
        def mul(s, a, b): return a * b
        def inv(s, a): return 1 / a
        def iszero(s, a): return a == 0
        def eq(s, a, b): return a == b
        def one(s): return Fraction(1)
    E = Curve(ainv, QF())
    Pq = E.mulk((Fraction(P[0]), Fraction(P[1])), q)
    x = Fraction(P[0])
    ev = lambda pol: sum(Fraction(c) * x ** i for i, c in enumerate(pol))
    return Pq[0] == ev(phi) / ev(psi2)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rows")
    ap.add_argument("--curve", nargs=5, type=int, required=True)
    ap.add_argument("--P", nargs=2, required=True)
    ap.add_argument("--Q", nargs=2, required=True)
    ap.add_argument("--q", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", nargs="*", type=int)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    P = tuple(Fraction(x) for x in a.P); Q = tuple(Fraction(x) for x in a.Q)
    assert check_divpoly(a.curve, P, a.q) and check_divpoly(a.curve, Q, a.q), "division polynomial check"
    rows = {int(d["r"]): d for d in csv.DictReader(open(a.rows))}
    rs = sorted(rows) if not a.only else [r for r in a.only if r in rows]
    fields = ["r", "g", "g_pari", "eligible_own", "w_own", "w_pari", "w2_own", "w2_pari", "w2_equal",
              "uP_own", "uP_pari", "uQ_own", "uQ_pari", "field_degrees_own"]
    with Pool(a.workers) as pool, open(a.out, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=fields); wr.writeheader()
        for res in pool.imap_unordered(row, [(a.curve, P, Q, a.q, r) for r in rs]):
            d = rows[res["r"]]
            res.update(g_pari=d["g"], w_pari=d["w"], w2_pari=d["w2"], uP_pari=d["uP"], uQ_pari=d["uQ"],
                       w2_equal=int(res["w2_own"] == int(d["w2"])))
            wr.writerow(res); fh.flush()
            print(res["r"], res["g"], d["g"], res["w_own"], d["w"], res["w2_equal"], res["eligible_own"], flush=True)

if __name__ == "__main__":
    main()
