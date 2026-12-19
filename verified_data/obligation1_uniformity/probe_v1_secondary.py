"""
Bounded exploratory probe (70/30 protocol):
1. Additional literal Kurihara checks D(l1, r) mod q on 389a1 at q = 7 and q = 13
   (confirming D(l1, r) == 0 mod q identically at completely split primes r).
2. Secondary rank-2 curve 433a1 (y^2 + x*y = x^3 + 1, P=(0,1), Q=(-1,1),
   N=433, c_inf=1, Tam=1, T=1, #Sha_an=1):
   Test whether the split-prime tame quadratic Mazur-Tate identity
     h_r == -c_inf * Tam * #Sha_an / T^2 * w_r^2 == -w_r^2 (mod q)
   holds on ALL completely split primes r including v_q(r-1) = 1 (without q^2 | r-1)
   at both q = 5 (anomalous on 433a1!) and q = 7 (nonanomalous).
"""
import json
import math
import os
import time
import numpy as np
from numba import njit

from probe_kurihara_split import (
    build_manin_389_from_scratch,
    kurihara_pair_sum,
    least_prim_root,
    tonelli_shanks,
)


def build_manin_prime_level(N, model):
    """Build primitive integer plus Manin eigensymbol for prime conductor N and Weierstrass model [a1,a2,a3,a4,a6]."""
    a1, a2, a3, a4, a6 = model
    n_sym = N + 1

    def p1_idx(c, d):
        c %= N
        d %= N
        if d == 0:
            return N
        return (c * pow(d, N - 2, N)) % N

    P_MOD = 1000000007
    rows = []

    def add_rel(d):
        if any(v % P_MOD != 0 for v in d.values()):
            rows.append(d)

    for i in range(n_sym):
        c, d = (i, 1) if i < N else (1, 0)
        j = p1_idx(d, -c)
        rel = {}
        rel[i] = (rel.get(i, 0) + 1) % P_MOD
        rel[j] = (rel.get(j, 0) + 1) % P_MOD
        add_rel(rel)

        c1, d1 = d % N, (-c - d) % N
        c2, d2 = d1 % N, (-c1 - d1) % N
        j1, j2 = p1_idx(c1, d1), p1_idx(c2, d2)
        rel = {}
        for k in (i, j1, j2):
            rel[k] = (rel.get(k, 0) + 1) % P_MOD
        add_rel(rel)

        jJ = p1_idx(-c, d)
        if i != jJ:
            add_rel({i: 1, jJ: P_MOD - 1})

    def heilbronn_merel(p):
        mats = []
        for a in range(1, p + 1):
            for d in range(1, p + 1):
                if a * d == p:
                    for c in range(0, d):
                        mats.append((a, 0, c, d))
                    for b in range(1, a):
                        mats.append((a, b, 0, d))
                elif a * d > p:
                    rem = a * d - p
                    for b in range(1, a):
                        if rem % b == 0:
                            c = rem // b
                            if 1 <= c < d:
                                mats.append((a, b, c, d))
        return mats

    def ap_small(p):
        cnt = 1
        for x in range(p):
            rhs = (x * x * x + a2 * x * x + a4 * x + a6) % p
            b1 = (a1 * x + a3) % p
            for y in range(p):
                if (y * y + b1 * y - rhs) % p == 0:
                    cnt += 1
        return p + 1 - cnt

    for p in (2, 3, 5, 7, 11):
        ap = ap_small(p)
        mats = heilbronn_merel(p)
        for i in range(n_sym):
            c, d = (i, 1) if i < N else (1, 0)
            rel = {i: (-ap) % P_MOD}
            for (ma, mb, mc, md) in mats:
                nc = (c * ma + d * mc) % N
                nd = (c * mb + d * md) % N
                if nc == 0 and nd == 0:
                    continue
                j = p1_idx(nc, nd)
                rel[j] = (rel.get(j, 0) + 1) % P_MOD
            add_rel(rel)

    pivots = {}
    for row in rows:
        r = {k: v % P_MOD for k, v in row.items() if v % P_MOD != 0}
        while r:
            col = min(r.keys())
            if col in pivots:
                piv = pivots[col]
                factor = r[col]
                for k, v in piv.items():
                    nv = (r.get(k, 0) - factor * v) % P_MOD
                    if nv == 0:
                        r.pop(k, None)
                    else:
                        r[k] = nv
            else:
                inv = pow(r[col], P_MOD - 2, P_MOD)
                pivots[col] = {k: (v * inv) % P_MOD for k, v in r.items()}
                break

    free_cols = [c for c in range(n_sym) if c not in pivots]
    assert len(free_cols) == 1, f"Expected dim 1, got {len(free_cols)}"
    fc = free_cols[0]
    vec = [0] * n_sym
    vec[fc] = 1
    for col in sorted(pivots.keys(), reverse=True):
        s = 0
        for k, v in pivots[col].items():
            if k != col:
                s = (s + v * vec[k]) % P_MOD
        vec[col] = (-s) % P_MOD

    def rat_recon(a, m):
        r0, r1 = m, a % m
        t0, t1 = 0, 1
        bound = int(math.isqrt(m // 2))
        while r1 > bound:
            q = r0 // r1
            r0, r1 = r1, r0 - q * r1
            t0, t1 = t1, t0 - q * t1
        if t1 < 0:
            r1, t1 = -r1, -t1
        return r1, t1

    rats = [rat_recon(v, P_MOD) for v in vec]
    lcm_d = 1
    for num, den in rats:
        lcm_d = math.lcm(lcm_d, den)
    ints = [num * (lcm_d // den) for num, den in rats]
    g = 0
    for x in ints:
        g = math.gcd(g, abs(x))
    ints = [x // g for x in ints]

    # Verify exact integer S, T, J, and T_2..T_13
    for i in range(n_sym):
        c, d = (i, 1) if i < N else (1, 0)
        assert ints[i] + ints[p1_idx(d, -c)] == 0
        c1, d1 = d % N, (-c - d) % N
        c2, d2 = d1 % N, (-c1 - d1) % N
        assert ints[i] + ints[p1_idx(c1, d1)] + ints[p1_idx(c2, d2)] == 0
        assert ints[i] == ints[p1_idx(-c, d)]
    for p in (2, 3, 5, 7, 11, 13):
        ap = ap_small(p)
        mats = heilbronn_merel(p)
        for i in range(n_sym):
            c, d = (i, 1) if i < N else (1, 0)
            s = 0
            for (ma, mb, mc, md) in mats:
                nc = (c * ma + d * mc) % N
                nd = (c * mb + d * md) % N
                if nc == 0 and nd == 0:
                    continue
                s += ints[p1_idx(nc, nd)]
            assert s == ap * ints[i]
    return np.array(ints, dtype=np.int64)


@njit
def eval_ms_prime(a, b, N, table):
    a = a % b
    if a == 0:
        return 0
    q_prev = 0
    q_curr = 1
    total = -table[0]
    r_prev = b
    r_curr = a
    while r_curr > 0:
        quot = r_prev // r_curr
        r_next = r_prev - quot * r_curr
        q_next = quot * q_curr + q_prev
        c = q_next % N
        d = q_curr % N
        if d == 0:
            idx = N
        else:
            inv = 1
            base = d
            exp = N - 2
            while exp > 0:
                if exp & 1:
                    inv = (inv * base) % N
                base = (base * base) % N
                exp >>= 1
            idx = (c * inv) % N
        total += table[idx]
        r_prev = r_curr
        r_curr = r_next
        q_prev = q_curr
        q_curr = q_next
    return total


@njit
def mt_quad_sum_prime(r, g, q, N, table):
    logr = np.empty(r, dtype=np.int64)
    logr[0] = -1
    cur = 1
    for e in range(r - 1):
        j = (-e) % q
        logr[cur] = (j * (j - 1)) // 2
        cur = (cur * g) % r
    total = 0
    for a in range(1, r):
        w = logr[a]
        if w != 0:
            total += w * eval_ms_prime(a, r, N, table)
    return total


# General EC arithmetic for 433a1: y^2 + x*y = x^3 + 1
def ec433_add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2 + x1) % p == 0:
            return None
        num = (3 * x1 * x1 - y1) % p
        den = (2 * y1 + x1) % p
    else:
        num = (y2 - y1) % p
        den = (x2 - x1) % p
    lam = (num * pow(den, p - 2, p)) % p
    x3 = (lam * lam + lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1 - x3) % p
    return (x3, y3)


def ec433_neg(P, p):
    if P is None:
        return None
    return (P[0], (-P[1] - P[0]) % p)


def ec433_mul(k, P, p):
    if k == 0 or P is None:
        return None
    if k < 0:
        k = -k
        P = ec433_neg(P, p)
    R = None
    B = P
    while k > 0:
        if k & 1:
            R = ec433_add(R, B, p)
        B = ec433_add(B, B, p)
        k >>= 1
    return R


def miller433(q, T, X, p):
    if X is None or T is None:
        return None
    xX, yX = X
    R = T
    f = 1
    for bit in bin(q)[3:]:
        xR, yR = R
        den = (2 * yR + xR) % p
        if den == 0:
            lval = (xX - xR) % p
            if lval == 0:
                return None
            f = (f * f * lval) % p
            R = None
        else:
            lam = ((3 * xR * xR - yR) * pow(den, p - 2, p)) % p
            lval = ((yX - yR) - lam * (xX - xR)) % p
            x2 = (lam * lam + lam - 2 * xR) % p
            y2 = (lam * (xR - x2) - yR - x2) % p
            vval = (xX - x2) % p
            if lval == 0 or vval == 0:
                return None
            f = (f * f * lval * pow(vval, p - 2, p)) % p
            R = (x2, y2)
        if bit == '1':
            if R is None:
                R = T
                continue
            xR, yR = R
            xT, yT = T
            if xR == xT:
                if (yR + yT + xR) % p == 0:
                    lval = (xX - xR) % p
                    if lval == 0:
                        return None
                    f = (f * lval) % p
                    R = None
                else:
                    den = (2 * yR + xR) % p
                    lam = ((3 * xR * xR - yR) * pow(den, p - 2, p)) % p
                    lval = ((yX - yR) - lam * (xX - xR)) % p
                    x3 = (lam * lam + lam - xR - xT) % p
                    y3 = (lam * (xR - x3) - yR - x3) % p
                    vval = (xX - x3) % p
                    if lval == 0 or vval == 0:
                        return None
                    f = (f * lval * pow(vval, p - 2, p)) % p
                    R = (x3, y3)
            else:
                lam = ((yT - yR) * pow((xT - xR) % p, p - 2, p)) % p
                lval = ((yX - yR) - lam * (xX - xR)) % p
                x3 = (lam * lam + lam - xR - xT) % p
                y3 = (lam * (xR - x3) - yR - x3) % p
                vval = (xX - x3) % p
                if lval == 0 or vval == 0:
                    return None
                f = (f * lval * pow(vval, p - 2, p)) % p
                R = (x3, y3)
    assert R is None
    return f


def pts433(r, count=40):
    pts = []
    inv2 = (r + 1) // 2
    for x in range(2, r):
        # y^2 + x*y = x^3 + 1 <=> (2y + x)^2 = 4x^3 + x^2 + 4
        disc = (4 * x * x * x + x * x + 4) % r
        if disc == 0:
            pts.append((x, (-x * inv2) % r))
        elif pow(disc, (r - 1) // 2, r) == 1:
            sv = tonelli_shanks(disc, r)
            pts.append((x, ((sv - x) * inv2) % r))
        if len(pts) >= count:
            break
    return pts


def tate433(q, T, X, r, spts):
    if X is None:
        return 1
    exp = (r - 1) // q
    for S in spts:
        XS = ec433_add(X, S, r)
        if XS is None:
            continue
        a = miller433(q, T, XS, r)
        b = miller433(q, T, S, r)
        if a is not None and b is not None:
            return pow((a * pow(b, r - 2, r)) % r, exp, r)
    raise RuntimeError("No shift")


def weil433(q, T1, T2, r, spts):
    if T1 is None or T2 is None or T1 == T2:
        return 1
    for S in spts:
        nS = ec433_neg(S, r)
        A, B = ec433_add(T2, S, r), ec433_add(T1, nS, r)
        if A is None or B is None:
            continue
        a1 = miller433(q, T1, A, r)
        b1 = miller433(q, T1, S, r)
        a2 = miller433(q, T2, B, r)
        b2 = miller433(q, T2, nS, r)
        if a1 is not None and b1 is not None and a2 is not None and b2 is not None:
            return (a1 * b2 * pow((b1 * a2) % r, r - 2, r)) % r
    raise RuntimeError("No shift")


def dlog_mu(val, zeta, q, r):
    cur = 1
    for i in range(q):
        if cur == val:
            return i
        cur = (cur * zeta) % r
    raise RuntimeError("not in mu_q")


@njit
def count_433_batch(primes, q):
    """Fast BSGS split filter on 433a1 for P=(0,1), Q=(-1,1)."""
    out = np.zeros(len(primes), dtype=np.uint8)
    for idx in range(len(primes)):
        r = primes[idx]
        # Quick check via P=(0,1)
        kmax = int((2.0 * math.sqrt(float(r)) + 2.0) / q) + 1
        m = int(math.sqrt(float(kmax))) + 1
        hsize = 16
        while hsize < 4 * m:
            hsize <<= 1
        hmask = hsize - 1
        ht = np.full(hsize, -2, dtype=np.int64)
        # inline ec433 add
        cx, cy, cinf = 0, 0, True
        px, py = 0, 1
        for _ in range(m):
            key = -1 if cinf else cx
            slot = (key ^ (key >> 16)) & hmask
            while ht[slot] != -2 and ht[slot] != key:
                slot = (slot + 1) & hmask
            ht[slot] = key
            if cinf:
                cx, cy, cinf = px, py, False
            elif cx == px and (cy + py + cx) % r == 0:
                cx, cy, cinf = 0, 0, True
            else:
                if cx == px:
                    num = (3 * cx * cx - cy) % r
                    den = (2 * cy + cx) % r
                else:
                    num = (py - cy) % r
                    den = (px - cx) % r
                # Euclidean inv
                t0, t1 = 0, 1
                r0, r1 = r, den % r
                while r1 != 0:
                    qq = r0 // r1
                    r0, r1 = r1, r0 - qq * r1
                    t0, t1 = t1, t0 - qq * t1
                inv = t0 + r if t0 < 0 else t0
                lam = (num * inv) % r
                nx = (lam * lam + lam - cx - px) % r
                ny = (lam * (cx - nx) - cy - nx) % r
                cx, cy, cinf = nx, ny, False
        mx, my, minf = cx, cy, cinf
        # Compute Q0 = ((r-1)//q) * P
        k = (r - 1) // q
        rx, ry, rinf = 0, 0, True
        bx, by, binf = px, py, False
        while k > 0:
            if k & 1:
                if rinf:
                    rx, ry, rinf = bx, by, binf
                elif not binf:
                    if rx == bx and (ry + by + rx) % r == 0:
                        rx, ry, rinf = 0, 0, True
                    else:
                        if rx == bx:
                            num = (3 * rx * rx - ry) % r
                            den = (2 * ry + rx) % r
                        else:
                            num = (by - ry) % r
                            den = (bx - rx) % r
                        t0, t1 = 0, 1
                        r0, r1 = r, den % r
                        while r1 != 0:
                            qq = r0 // r1
                            r0, r1 = r1, r0 - qq * r1
                            t0, t1 = t1, t0 - qq * t1
                        inv = t0 + r if t0 < 0 else t0
                        lam = (num * inv) % r
                        nx = (lam * lam + lam - rx - bx) % r
                        ny = (lam * (rx - nx) - ry - nx) % r
                        rx, ry, rinf = nx, ny, False
            # double B
            if not binf:
                den = (2 * by + bx) % r
                if den == 0:
                    bx, by, binf = 0, 0, True
                else:
                    num = (3 * bx * bx - by) % r
                    t0, t1 = 0, 1
                    r0, r1 = r, den % r
                    while r1 != 0:
                        qq = r0 // r1
                        r0, r1 = r1, r0 - qq * r1
                        t0, t1 = t1, t0 - qq * t1
                    inv = t0 + r if t0 < 0 else t0
                    lam = (num * inv) % r
                    nx = (lam * lam + lam - 2 * bx) % r
                    ny = (lam * (bx - nx) - by - nx) % r
                    bx, by, binf = nx, ny, False
            k >>= 1
        # giant steps
        hit = False
        neg_my = (-my - mx) % r
        for sign in (0, 1):
            if hit:
                break
            gx, gy, ginf = rx, ry, rinf
            sx, sy, sinf = (mx, neg_my, minf) if sign == 0 else (mx, my, minf)
            start_i = 0 if sign == 0 else 1
            if sign == 1 and not sinf:
                if ginf:
                    gx, gy, ginf = sx, sy, sinf
                elif gx == sx and (gy + sy + gx) % r == 0:
                    gx, gy, ginf = 0, 0, True
                else:
                    if gx == sx:
                        num = (3 * gx * gx - gy) % r
                        den = (2 * gy + gx) % r
                    else:
                        num = (sy - gy) % r
                        den = (sx - gx) % r
                    t0, t1 = 0, 1
                    r0, r1 = r, den % r
                    while r1 != 0:
                        qq = r0 // r1
                        r0, r1 = r1, r0 - qq * r1
                        t0, t1 = t1, t0 - qq * t1
                    inv = t0 + r if t0 < 0 else t0
                    lam = (num * inv) % r
                    nx = (lam * lam + lam - gx - sx) % r
                    ny = (lam * (gx - nx) - gy - nx) % r
                    gx, gy, ginf = nx, ny, False
            for _ in range(start_i, m + 1):
                key = -1 if ginf else gx
                slot = (key ^ (key >> 16)) & hmask
                while True:
                    v = ht[slot]
                    if v == key:
                        hit = True
                        break
                    if v == -2:
                        break
                    slot = (slot + 1) & hmask
                if hit:
                    break
                if not sinf:
                    if ginf:
                        gx, gy, ginf = sx, sy, sinf
                    elif gx == sx and (gy + sy + gx) % r == 0:
                        gx, gy, ginf = 0, 0, True
                    else:
                        if gx == sx:
                            num = (3 * gx * gx - gy) % r
                            den = (2 * gy + gx) % r
                        else:
                            num = (sy - gy) % r
                            den = (sx - gx) % r
                        t0, t1 = 0, 1
                        r0, r1 = r, den % r
                        while r1 != 0:
                            qq = r0 // r1
                            r0, r1 = r1, r0 - qq * r1
                            t0, t1 = t1, t0 - qq * t1
                        inv = t0 + r if t0 < 0 else t0
                        lam = (num * inv) % r
                        nx = (lam * lam + lam - gx - sx) % r
                        ny = (lam * (gx - nx) - gy - nx) % r
                        gx, gy, ginf = nx, ny, False
        if hit:
            out[idx] = 1
    return out


def find_basis_433(r, q, spts):
    # Direct exact card via BSGS on P=(0,1), Q=(-1,1) + points
    kmax = int((2.0 * math.sqrt(r) + 2.0) / q) + 1
    P = (0, 1)
    Q = (r - 1, 1)
    m = int(math.isqrt(kmax)) + 1
    baby = {}
    cur = None
    for j in range(m):
        if cur not in baby:
            baby[cur] = j
        cur = ec433_add(cur, P, r)
    step = cur
    neg_step = ec433_neg(step, r)
    Q0 = ec433_mul((r - 1) // q, P, r)
    ks = []
    g = Q0
    for i in range(m + 1):
        if g in baby:
            k = i * m + baby[g]
            if -kmax <= k <= kmax:
                ks.append(k)
        g = ec433_add(g, neg_step, r)
    g = ec433_add(Q0, step, r)
    for i in range(1, m + 2):
        if g in baby:
            k = -i * m + baby[g]
            if -kmax <= k <= kmax:
                ks.append(k)
        g = ec433_add(g, step, r)
    ks = sorted(set(ks))
    if len(ks) >= 2:
        ordP = ks[1] - ks[0]
        if ec433_mul(ordP, P, r) is None:
            k0 = ks[0]
            first = k0 - ((k0 + kmax) // ordP) * ordP
            ks = list(range(first, kmax + 1, ordP))
    cands = [k for k in ks if ec433_mul((r - 1) // q - k, Q, r) is None]
    for R in spts[:10]:
        cands = [k for k in cands if ec433_mul((r - 1) // q - k, R, r) is None]
        if len(cands) <= 1:
            break
    if len(cands) != 1:
        return None
    card = (r - 1) - cands[0] * q
    if card % (q * q) != 0:
        return None
    e_q = 0
    m_prime = card
    while m_prime % q == 0:
        e_q += 1
        m_prime //= q
    sylow = []
    for R in spts:
        U = ec433_mul(m_prime, R, r)
        if U is None:
            continue
        cur = U
        c = 0
        while cur is not None and c < e_q:
            cur = ec433_mul(q, cur, r)
            c += 1
        if cur is not None:
            return None
        sylow.append((c, U))
    if not sylow:
        return None
    sylow.sort(key=lambda x: -x[0])
    a, g1 = sylow[0]
    if a == e_q:
        return None
    T1 = ec433_mul(q ** (a - 1), g1, r)
    T1m = {}
    cur = T1
    for s in range(1, q):
        T1m[cur] = s
        cur = ec433_add(cur, T1, r)
    for c_orig, h in sylow[1:]:
        cur_h, c = h, c_orig
        while cur_h is not None and c >= 1:
            top = ec433_mul(q ** (c - 1), cur_h, r)
            if top is None:
                c -= 1
                continue
            if top not in T1m:
                ev = weil433(q, T1, top, r, spts)
                assert ev != 1 and pow(ev, q, r) == 1
                return card, T1, top, ev
            s = T1m[top]
            corr = ec433_mul(s * (q ** (a - c)), g1, r)
            cur_h = ec433_add(cur_h, ec433_neg(corr, r), r)
            c -= 1
    return None


def main():
    t0 = time.time()
    out = {"kurihara_389_extra": [], "secondary_433a1": {}}

    # Part A: Extra literal Kurihara checks on 389a1 at q=7 and q=13
    t389 = build_manin_389_from_scratch()
    if int(kurihara_pair_sum(41, 61, least_prim_root(41), least_prim_root(61), 5, t389)) == 6:
        t389 = -t389
    for q, l1, r in [(7, 113, 38711), (7, 113, 66977), (13, 131, 203659)]:
        g1, gr = least_prim_root(l1), least_prim_root(r)
        val = int(kurihara_pair_sum(l1, r, g1, gr, q, t389))
        print(f"389a1 Kurihara (q={q}, l1={l1}, split r={r}): D = {val}, D mod q = {val % q}", flush=True)
        out["kurihara_389_extra"].append({"q": q, "l1": l1, "r": r, "D": val, "D_mod_q": val % q})

    # Part B: Secondary rank-2 curve 433a1 (c_inf=1, Tam=1, T=1, den=2)
    t433 = build_manin_prime_level(433, [1, 0, 0, 0, 1])
    # Fix sign via even twist D=5: sum_{a=1}^4 (a/5) M(a/5) = +sqrt(5) L(E^5, 1) / Omega >= 0
    # Wait: check D=5, 8, 12, 13 until nonzero!
    for D, chi in [(5, {1:1, 2:-1, 3:-1, 4:1}), (8, {1:1, 3:-1, 5:-1, 7:1}), (13, {1:1,2:-1,3:1,4:1,5:-1,6:-1,7:-1,8:-1,9:1,10:1,11:-1,12:1})]:
        s = sum(v * int(eval_ms_prime(a, D, 433, t433)) for a, v in chi.items())
        if s != 0:
            if s < 0:
                t433 = -t433
                s = -s
            print(f"433a1 Manin table built & oriented via D={D} twist sum={s} > 0 (den=2)", flush=True)
            break

    # Sieve primes up to 500,000
    from split_prime_experiment import sieve_primes_congr1
    P433 = (0, 1)
    for q, Xmax in [(5, 150_000), (7, 400_000)]:
        primes = sieve_primes_congr1(Xmax, q)
        primes = primes[primes != 433]
        flags = count_433_batch(primes, q)
        cands = primes[flags == 1]
        rows = []
        v1_tot = v1_match = v2_tot = v2_match = 0
        inv2_q = pow(2, q - 2, q)
        for r_np in cands:
            r = int(r_np)
            if r < 100:
                continue
            spts = pts433(r, count=40)
            res = find_basis_433(r, q, spts)
            if res is None:
                continue
            card, T1, T2, ev = res
            gr = least_prim_root(r)
            zeta = pow(gr, (r - 1) // q, r)
            eps = dlog_mu(ev, zeta, q, r)
            Q433 = (r - 1, 1)
            vP = (dlog_mu(tate433(q, T1, P433, r, spts), zeta, q, r), dlog_mu(tate433(q, T2, P433, r, spts), zeta, q, r))
            vQ = (dlog_mu(tate433(q, T1, Q433, r, spts), zeta, q, r), dlog_mu(tate433(q, T2, Q433, r, spts), zeta, q, r))
            det = (vP[0] * vQ[1] - vP[1] * vQ[0]) % q
            w_sq = pow((det * pow(eps, q - 2, q)) % q, 2, q)
            # Raw integer sum with primitive 2*M^+: divide by 2 mod q to get full-period h_r (c_inf=1 -> Omega_0 = Omega_full)
            H_raw = int(mt_quad_sum_prime(r, gr, q, 433, t433))
            h_full = (H_raw * inv2_q) % q
            pred = (-w_sq) % q  # -c_inf * Tam * Sha / T^2 * w^2 = -1 * w^2
            vq = 0
            tmp = r - 1
            while tmp % q == 0:
                vq += 1
                tmp //= q
            ok = (h_full == pred)
            if vq == 1:
                v1_tot += 1
                if ok:
                    v1_match += 1
            else:
                v2_tot += 1
                if ok:
                    v2_match += 1
            rows.append({
                "r": r, "v_q": vq, "w_sq": w_sq, "H_raw": H_raw,
                "h_full_mod_q": h_full, "pred_minus1_wsq": pred, "match": ok,
            })
        print(
            f"433a1 q={q} (X={Xmax:,d}): split={len(rows)}, "
            f"v=1 match (-1*w^2)={v1_match}/{v1_tot}, v>=2 match (-1*w^2)={v2_match}/{v2_tot}",
            flush=True,
        )
        out["secondary_433a1"][str(q)] = {
            "X": Xmax, "v1_match": v1_match, "v1_total": v1_tot,
            "v2_match": v2_match, "v2_total": v2_tot, "rows": rows,
        }

    out["elapsed_sec"] = round(time.time() - t0, 3)
    dst = os.path.join(os.path.dirname(__file__), "probe_v1_secondary.json")
    with open(dst, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Done in {out['elapsed_sec']}s -> {dst}", flush=True)


if __name__ == "__main__":
    main()
