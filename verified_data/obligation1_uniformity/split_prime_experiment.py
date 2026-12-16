"""
Clean-room bounded experiment for Obligation #1 (Uniformity Wall) on E = 389a1.
Curve: y^2 + y = x^3 + x^2 - 2x, Mordell-Weil basis P = (0, 0), Q = (1, 0).

At q in {5, 7, 11, 13}, scans ALL good primes r <= X_q splitting completely in Q(E[q]):
  - X_5  =   2,000,000
  - X_7  =  10,000,000
  - X_11 =  50,000,000
  - X_13 = 100,000,000

For every completely split prime r <= X_q:
  1. Provably certifies E(F_r)[q] ~ (Z/q)^2 by exhibiting an explicit basis (T1, T2)
     with nontrivial Weil pairing e_q(T1, T2) != 1.
  2. Computes exact local Kummer images v_P, v_Q in E(F_r)/qE(F_r) ~ F_q^2 via the
     reduced Tate pairing t_q(T_i, X) (valid even when q^3 | #E(F_r)), and w_r^2 mod q.
  3. Fixes the smallest Kurihara length-two certificate pair A_q = (l1, l2):
       q=5: (41, 61), q=7: (113, 673), q=11: (397, 991), q=13: (131, 911),
     computes the dual basis (P', Q') of E(Q)/q for A_q, and classifies the
     singular image span of:
       - Full relaxed Selmer H_{A_q, r} (100% since Sha[q]=0 at q=5,7,11,13)
       - Cohomological length-two span H_{l1, r} + H_{l2, r} (dim 2 iff not nonzero collinear)
       - Transverse full-rank Kummer stratum (w_r != 0, both H_{l1,r} and H_{l2,r} give
         distinct 1-D singular lines spanning H^1(Q_r, W)/L_r)
  4. On a bounded subset of split primes at each q (including both v_q(r-1)=1 and >=2),
     directly evaluates from a scratch-built level-389 Manin table:
       - Literal Kurihara length-two derivatives D(l1, r) mod q and D(l2, r) mod q
       - Tame quadratic Mazur-Tate moment H_r mod q, testing h_r / w_r^2 == -2 (mod q)
         on BOTH v_q(r-1) >= 2 AND v_q(r-1) == 1 split primes.
"""
import json
import math
import os
import time
import numpy as np
from numba import njit, prange

from probe_kurihara_split import (
    build_manin_389_from_scratch,
    kurihara_pair_sum,
    mt_quad_sum,
    least_prim_root,
    tonelli_shanks,
)


@njit
def powmod(a, e, m):
    res = 1
    base = a % m
    while e > 0:
        if e & 1:
            res = (res * base) % m
        base = (base * base) % m
        e >>= 1
    return res


@njit
def modinv_j(a, m):
    a %= m
    if a < 0:
        a += m
    t0, t1 = 0, 1
    r0, r1 = m, a
    while r1 != 0:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t0 < 0:
        t0 += m
    return t0


@njit
def ec_add_j(x1, y1, inf1, x2, y2, inf2, p):
    if inf1:
        return x2, y2, inf2
    if inf2:
        return x1, y1, inf1
    if x1 == x2:
        if (y1 + y2 + 1) % p == 0:
            return 0, 0, True
        num = (3 * x1 * x1 + 2 * x1 - 2) % p
        den = (2 * y1 + 1) % p
    else:
        num = (y2 - y1) % p
        den = (x2 - x1) % p
    inv = modinv_j(den, p)
    lam = (num * inv) % p
    x3 = (lam * lam - 1 - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1 - 1) % p
    return x3, y3, False


@njit
def ec_mul_j(k, x, y, inf, p):
    if k == 0 or inf:
        return 0, 0, True
    if k < 0:
        k = -k
        y = (-y - 1) % p
    rx, ry, rinf = 0, 0, True
    bx, by, binf = x, y, inf
    while k > 0:
        if k & 1:
            rx, ry, rinf = ec_add_j(rx, ry, rinf, bx, by, binf, p)
        bx, by, binf = ec_add_j(bx, by, binf, bx, by, binf, p)
        k >>= 1
    return rx, ry, rinf


@njit
def ts_njit(n, p):
    n %= p
    if n == 0:
        return 0
    if p % 4 == 3:
        return powmod(n, (p + 1) // 4, p)
    Q = p - 1
    S = 0
    while (Q & 1) == 0:
        Q >>= 1
        S += 1
    z = 2
    while powmod(z, (p - 1) // 2, p) != p - 1:
        z += 1
    M = S
    c = powmod(z, Q, p)
    t = powmod(n, Q, p)
    R = powmod(n, (Q + 1) // 2, p)
    while t != 1:
        i = 1
        tmp = (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = powmod(c, 1 << (M - i - 1), p)
        M = i
        c = (b * b) % p
        t = (t * c) % p
        R = (R * b) % p
    return R


@njit
def sieve_primes_congr1(X, q):
    """Segmented/simple odd sieve up to X returning primes r <= X with r == 1 (mod q), r != 389."""
    limit = X
    is_comp = np.zeros((limit >> 1) + 1, dtype=np.uint8)
    s = int(math.sqrt(float(limit)))
    for i in range(3, s + 1, 2):
        if is_comp[i >> 1] == 0:
            for j in range(i * i, limit + 1, 2 * i):
                is_comp[j >> 1] = 1
    # Count primes == 1 mod q
    step = 2 * q
    cnt = 0
    for r in range(step + 1, limit + 1, step):
        if r != 389 and is_comp[r >> 1] == 0:
            cnt += 1
    out = np.empty(cnt, dtype=np.int64)
    idx = 0
    for r in range(step + 1, limit + 1, step):
        if r != 389 and is_comp[r >> 1] == 0:
            out[idx] = r
            idx += 1
    return out


@njit
def bsgs_split_filter_point(r, q, px, py):
    """Test if [(r-1)/q] P == [k] P for some |k| <= ceil((2*sqrt(r)+2)/q).
    Returns True if a match exists (necessary condition for E(F_r)[q] == (Z/q)^2)."""
    kmax = int((2.0 * math.sqrt(float(r)) + 2.0) / q) + 1
    m = int(math.sqrt(float(kmax))) + 1
    # Open-addressing hash table of power-of-2 size >= 4*m
    hsize = 16
    while hsize < 4 * m:
        hsize <<= 1
    hmask = hsize - 1
    ht = np.full(hsize, -2, dtype=np.int64)  # -2 = empty, -1 = point at infinity

    cx, cy, cinf = 0, 0, True
    for j in range(m):
        key = -1 if cinf else cx
        slot = (key ^ (key >> 16)) & hmask
        while ht[slot] != -2 and ht[slot] != key:
            slot = (slot + 1) & hmask
        ht[slot] = key
        cx, cy, cinf = ec_add_j(cx, cy, cinf, px, py, False, r)

    mx, my, minf = cx, cy, cinf
    q0x, q0y, q0inf = ec_mul_j((r - 1) // q, px, py, False, r)
    neg_my = (-my - 1) % r
    for sign in (0, 1):
        gx, gy, ginf = q0x, q0y, q0inf
        step_x, step_y, step_inf = (mx, neg_my, minf) if sign == 0 else (mx, my, minf)
        start_i = 0 if sign == 0 else 1
        if sign == 1:
            gx, gy, ginf = ec_add_j(gx, gy, ginf, step_x, step_y, step_inf, r)
        for i in range(start_i, m + 1):
            key = -1 if ginf else gx
            slot = (key ^ (key >> 16)) & hmask
            while True:
                v = ht[slot]
                if v == key:
                    return True
                if v == -2:
                    break
                slot = (slot + 1) & hmask
            gx, gy, ginf = ec_add_j(gx, gy, ginf, step_x, step_y, step_inf, r)
    return False


@njit(parallel=True)
def filter_split_candidates(primes, q):
    n = len(primes)
    flags = np.zeros(n, dtype=np.uint8)
    for idx in prange(n):
        r = primes[idx]
        # Test P=(0,0) first (always on E(F_r))
        if not bsgs_split_filter_point(r, q, 0, 0):
            continue
        # Test Q=(1,0) second (always on E(F_r))
        if not bsgs_split_filter_point(r, q, 1, 0):
            continue
        # Test a third deterministic point on E(F_r) to eliminate almost all cyclic false positives
        ok3 = True
        for x in range(2, 50):
            disc = (4 * x * x * x + 4 * x * x - 8 * x + 1) % r
            if disc != 0 and powmod(disc, (r - 1) // 2, r) == 1:
                sv = ts_njit(disc, r)
                y = ((sv - 1) * ((r + 1) >> 1)) % r
                if not bsgs_split_filter_point(r, q, x, y):
                    ok3 = False
                break
        if ok3:
            flags[idx] = 1
    return flags


# Exact Miller algorithm (Python arbitrary-int safe, fast for ~300 split primes)
def ec_add_py(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2 + 1) % p == 0:
            return None
        num = (3 * x1 * x1 + 2 * x1 - 2) % p
        den = (2 * y1 + 1) % p
    else:
        num = (y2 - y1) % p
        den = (x2 - x1) % p
    lam = (num * pow(den, p - 2, p)) % p
    x3 = (lam * lam - 1 - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1 - 1) % p
    return (x3, y3)


def ec_neg_py(P, p):
    if P is None:
        return None
    return (P[0], (-P[1] - 1) % p)


def ec_mul_py(k, P, p):
    if k == 0 or P is None:
        return None
    if k < 0:
        k = -k
        P = ec_neg_py(P, p)
    R = None
    B = P
    while k > 0:
        if k & 1:
            R = ec_add_py(R, B, p)
        B = ec_add_py(B, B, p)
        k >>= 1
    return R


def miller_f(q, T, X, p):
    """Evaluate f_{q, T}(X) on E: y^2 + y = x^3 + x^2 - 2x mod p.
    Returns None if X hits a zero/pole of any intermediate line."""
    if X is None or T is None:
        return None
    xX, yX = X
    R = T
    f = 1
    bits = bin(q)[3:]  # skip '0b1'
    for bit in bits:
        # Doubling R -> 2R
        xR, yR = R
        den = (2 * yR + 1) % p
        if den == 0:
            # 2R = O, line is vertical x - xR
            lval = (xX - xR) % p
            if lval == 0:
                return None
            f = (f * f * lval) % p
            R = None
        else:
            lam = ((3 * xR * xR + 2 * xR - 2) * pow(den, p - 2, p)) % p
            lval = ((yX - yR) - lam * (xX - xR)) % p
            x2 = (lam * lam - 1 - 2 * xR) % p
            y2 = (lam * (xR - x2) - yR - 1) % p
            R2 = (x2, y2)
            vval = (xX - x2) % p
            if lval == 0 or vval == 0:
                return None
            f = (f * f * lval * pow(vval, p - 2, p)) % p
            R = R2

        if bit == '1':
            if R is None:
                R = T
                continue
            xR, yR = R
            xT, yT = T
            if xR == xT:
                if (yR + yT + 1) % p == 0:
                    # R + T = O, line is vertical x - xR, no denominator vertical
                    lval = (xX - xR) % p
                    if lval == 0:
                        return None
                    f = (f * lval) % p
                    R = None
                else:
                    den = (2 * yR + 1) % p
                    lam = ((3 * xR * xR + 2 * xR - 2) * pow(den, p - 2, p)) % p
                    lval = ((yX - yR) - lam * (xX - xR)) % p
                    x3 = (lam * lam - 1 - xR - xT) % p
                    y3 = (lam * (xR - x3) - yR - 1) % p
                    vval = (xX - x3) % p
                    if lval == 0 or vval == 0:
                        return None
                    f = (f * lval * pow(vval, p - 2, p)) % p
                    R = (x3, y3)
            else:
                lam = ((yT - yR) * pow((xT - xR) % p, p - 2, p)) % p
                lval = ((yX - yR) - lam * (xX - xR)) % p
                x3 = (lam * lam - 1 - xR - xT) % p
                y3 = (lam * (xR - x3) - yR - 1) % p
                vval = (xX - x3) % p
                if lval == 0 or vval == 0:
                    return None
                f = (f * lval * pow(vval, p - 2, p)) % p
                R = (x3, y3)
    assert R is None, "T is not q-torsion!"
    return f


def random_points_on_E(r, count=40, start_x=2):
    pts = []
    inv2 = (r + 1) // 2
    x = start_x
    while len(pts) < count and x < r:
        disc = (4 * x * x * x + 4 * x * x - 8 * x + 1) % r
        if disc == 0:
            y = (-inv2) % r
            pts.append((x, y))
        elif pow(disc, (r - 1) // 2, r) == 1:
            sv = tonelli_shanks(disc, r)
            y = ((sv - 1) * inv2) % r
            pts.append((x, y))
        x += 1
    return pts


def tate_pairing(q, T, X, r, shift_pts):
    """Reduced Tate pairing t_q(T, X) = (f_{q,T}(X+S) / f_{q,T}(S))^((r-1)/q) in mu_q(F_r)."""
    if X is None:
        return 1
    exp = (r - 1) // q
    for S in shift_pts:
        XS = ec_add_py(X, S, r)
        if XS is None:
            continue
        f1 = miller_f(q, T, XS, r)
        if f1 is None:
            continue
        f2 = miller_f(q, T, S, r)
        if f2 is None:
            continue
        val = (f1 * pow(f2, r - 2, r)) % r
        return pow(val, exp, r)
    raise RuntimeError("No valid shift point for Tate pairing")


def weil_pairing(q, T1, T2, r, shift_pts):
    """Exact Weil pairing e_q(T1, T2) in mu_q(F_r) using a single common shift S:
    e_q(T1, T2) = [f_{q, T1}(T2 + S) / f_{q, T1}(S)] / [f_{q, T2}(T1 - S) / f_{q, T2}(-S)]."""
    if T1 is None or T2 is None or T1 == T2:
        return 1
    for S in shift_pts:
        negS = ec_neg_py(S, r)
        T2pS = ec_add_py(T2, S, r)
        T1mS = ec_add_py(T1, negS, r)
        if T2pS is None or T1mS is None:
            continue
        a1 = miller_f(q, T1, T2pS, r)
        b1 = miller_f(q, T1, S, r)
        a2 = miller_f(q, T2, T1mS, r)
        b2 = miller_f(q, T2, negS, r)
        if a1 is not None and b1 is not None and a2 is not None and b2 is not None:
            num = (a1 * b2) % r
            den = (b1 * a2) % r
            return (num * pow(den, r - 2, r)) % r
    raise RuntimeError("No valid shift point for Weil pairing")


def exact_card_candidate(r, q):
    """Find exact #E(F_r) for a prime r passing the split filter (so #E(F_r) = r-1 - k*q with |k|<=2*sqrt(r)/q).
    Uses BSGS on E(F_r) and its quadratic twist (Mestre) to certify #E(F_r) uniquely."""
    if r <= 500:
        cnt = r + 1
        for x in range(r):
            d = (4 * x * x * x + 4 * x * x - 8 * x + 1) % r
            if d != 0:
                cnt += 1 if pow(d, (r - 1) // 2, r) == 1 else -1
        return cnt

    # Gather all k with |k| <= kmax such that [(r-1)/q - k] R = O for several points R on E(F_r)
    kmax = int((2.0 * math.sqrt(r) + 2.0) / q) + 1
    pts = [(0, 0), (1, 0)] + random_points_on_E(r, count=8, start_x=2)

    # Use BSGS on the point with largest order (test first few points) to find exact candidate set of k
    # First find all k in [-kmax, kmax] killing pts[0] using BSGS
    def candidate_ks_for_point(P):
        m = int(math.isqrt(kmax)) + 1
        baby = {}
        cur = None
        for j in range(m):
            if cur not in baby:
                baby[cur] = j
            cur = ec_add_py(cur, P, r)
        step = cur  # m*P
        neg_step = ec_neg_py(step, r)
        Q0 = ec_mul_py((r - 1) // q, P, r)
        # Q0 = k*P => k = i*m + j => Q0 - i*m*P = j*P
        ks = []
        # Positive i: 0..m
        g = Q0
        for i in range(m + 1):
            if g in baby:
                k = i * m + baby[g]
                if -kmax <= k <= kmax:
                    ks.append(k)
            g = ec_add_py(g, neg_step, r)
        # Negative i: -1..-m-1 => Q0 + |i|*m*P = j*P => k = -|i|*m + j
        g = ec_add_py(Q0, step, r)
        for i in range(1, m + 2):
            if g in baby:
                k = -i * m + baby[g]
                if -kmax <= k <= kmax:
                    ks.append(k)
            g = ec_add_py(g, step, r)
        # Wait: if order(P) < m, baby has smallest j; check full coset mod ord(P)
        # Compute exact order of P if ord(P) <= 2*kmax
        if len(ks) >= 2:
            ks = sorted(set(ks))
            # Find exact ord(P)
            ordP = ks[1] - ks[0]
            # Wait: could ordP be smaller if baby collision happened? Check [ordP]P == O
            if ec_mul_py(ordP, P, r) is None:
                # expand all k == ks[0] mod ordP in [-kmax, kmax]
                k0 = ks[0]
                first = k0 - ((k0 + kmax) // ordP) * ordP
                return list(range(first, kmax + 1, ordP))
        return sorted(set(ks))

    # Intersect across points until 1 candidate remains (or verify #E(F_r) via twist)
    cands = None
    for P in pts:
        if cands is None:
            cands = candidate_ks_for_point(P)
            if not cands:
                return None
        else:
            cands = [k for k in cands if ec_mul_py((r - 1) // q - k, P, r) is None]
            if not cands:
                return None
        if len(cands) == 1:
            break

    # Verify with extra points that every candidate kills them, and if >1 candidate remains, use quadratic twist
    if len(cands) > 1:
        # Filter by more points on E
        more_pts = random_points_on_E(r, count=20, start_x=100)
        for P in more_pts:
            cands = [k for k in cands if ec_mul_py((r - 1) // q - k, P, r) is None]
            if len(cands) <= 1:
                break

    # Always verify against quadratic twist E_d (Mestre) so fake multiples of small exponent cannot slip through!
    # Twist of (2y+1)^2 = 4x^3 + 4x^2 - 8x + 1 by nonresidue d:
    # Short Weierstrass: Y_s^2 = X^3 + 4X^2 - 32X + 16 -> twist Y_t^2 = X^3 + 4d X^2 - 32 d^2 X + 16 d^3
    d_nr = 2
    while pow(d_nr, (r - 1) // 2, r) != r - 1:
        d_nr += 1
    a2t = (4 * d_nr) % r
    a4t = (-32 * d_nr * d_nr) % r
    a6t = (16 * d_nr * d_nr * d_nr) % r

    def tw_add(P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % r == 0:
                return None
            lam = ((3 * x1 * x1 + 2 * a2t * x1 + a4t) * pow((2 * y1) % r, r - 2, r)) % r
        else:
            lam = ((y2 - y1) * pow((x2 - x1) % r, r - 2, r)) % r
        x3 = (lam * lam - a2t - x1 - x2) % r
        y3 = (lam * (x1 - x3) - y1) % r
        return (x3, y3)

    def tw_mul(n, P):
        R = None
        B = P
        while n > 0:
            if n & 1:
                R = tw_add(R, B)
            B = tw_add(B, B)
            n >>= 1
        return R

    tw_tested = 0
    for xt in range(1, 500):
        rhs = (xt * xt * xt + a2t * xt * xt + a4t * xt + a6t) % r
        if rhs != 0 and pow(rhs, (r - 1) // 2, r) == 1:
            yt = tonelli_shanks(rhs, r)
            Pt = (xt, yt)
            cands = [k for k in cands if tw_mul(r + 1 + (2 + k * q), Pt) is None]
            if not cands:
                return None
            tw_tested += 1
            if tw_tested >= 4 and len(cands) == 1:
                break
    if len(cands) != 1:
        return None
    card = (r - 1) - cands[0] * q
    return card if card % (q * q) == 0 else None


def find_q_torsion_basis(r, q, card, shift_pts):
    """Exact q-Sylow basis extraction for E(F_r)[q] ~ (Z/q)^2, even for skewed Sylow
    types like Z/q^4 x Z/q. Certifies independence via Weil pairing e_q(T1, T2) != 1."""
    e_q = 0
    m_prime = card
    while m_prime % q == 0:
        e_q += 1
        m_prime //= q
    if e_q < 2:
        return None

    # Collect q-Sylow elements and their exact q-power orders q^c
    sylow_elems = []
    for R in shift_pts:
        U = ec_mul_py(m_prime, R, r)
        if U is None:
            continue
        # Compute exact order q^c of U (and verify U^(q^{e_q}) == O)
        cur = U
        c = 0
        while cur is not None and c < e_q:
            cur = ec_mul_py(q, cur, r)
            c += 1
        if cur is not None:
            # Order of R does not divide card -> card is invalid
            return None
        sylow_elems.append((c, U))

    if not sylow_elems:
        return None

    # Sort descending by order exponent c so sylow_elems[0] has maximal order q^a
    sylow_elems.sort(key=lambda x: -x[0])
    a, g1 = sylow_elems[0]
    if a == e_q:
        # Cyclic q-Sylow subgroup -> E(F_r)[q] has dimension 1, NOT split!
        return None
    T1 = ec_mul_py(q ** (a - 1), g1, r)
    assert T1 is not None and ec_mul_py(q, T1, r) is None

    # Precompute multiples s*T1 for s = 1..q-1
    T1_mults = {}
    cur = T1
    for s in range(1, q):
        T1_mults[cur] = s
        cur = ec_add_py(cur, T1, r)

    # Reduce each other q-Sylow element h modulo <g1> until its top q-torsion part escapes <T1>
    for c_orig, h in sylow_elems[1:]:
        cur_h = h
        c = c_orig
        while cur_h is not None and c >= 1:
            top = ec_mul_py(q ** (c - 1), cur_h, r)
            if top is None:
                c -= 1
                continue
            if top not in T1_mults:
                # top is independent of T1! Certify via Weil pairing
                ev = weil_pairing(q, T1, top, r, shift_pts)
                assert ev != 1 and pow(ev, q, r) == 1, "Weil pairing failed on independent q-torsion!"
                return T1, top, ev
            # top == s * T1 = s * q^(a-1) * g1 => subtract s * q^(a-c) * g1 from cur_h
            s = T1_mults[top]
            corr = ec_mul_py(s * (q ** (a - c)), g1, r)
            cur_h = ec_add_py(cur_h, ec_neg_py(corr, r), r)
            c -= 1
    return None


def dlog_mu_q(val, zeta, q, r):
    """Discrete log of val in <zeta> of order q."""
    cur = 1
    for i in range(q):
        if cur == val:
            return i
        cur = (cur * zeta) % r
    raise RuntimeError("Value not in mu_q!")


def compute_aux_dual_basis(l1, l2, q):
    """Compute the localizations v_{l1}, v_{l2} of P=(0,0), Q=(1,0) in E(F_{l_i})/q ~ F_q
    and the dual basis (P', Q') of E(Q)/q such that loc_{l1}(P') != 0, loc_{l2}(P') = 0
    and loc_{l1}(Q') = 0, loc_{l2}(Q') != 0."""
    P = (0, 0)
    Q = (1, 0)
    rows = []
    for l in (l1, l2):
        # Count #E(F_l) directly (l < 2000)
        card = l + 1
        for x in range(l):
            d = (4 * x * x * x + 4 * x * x - 8 * x + 1) % l
            if d != 0:
                card += 1 if pow(d, (l - 1) // 2, l) == 1 else -1
        assert card % q == 0
        # Find a generator of the cyclic q-torsion E(F_l)[q]
        m_prime = card
        while m_prime % q == 0:
            m_prime //= q
        pts = random_points_on_E(l, count=30, start_x=2)
        T = None
        for R in pts:
            U = ec_mul_py(m_prime, R, l)
            if U is None:
                continue
            while True:
                Un = ec_mul_py(q, U, l)
                if Un is None:
                    T = U
                    break
                U = Un
            if T is not None:
                break
        assert T is not None
        g = least_prim_root(l)
        zeta = pow(g, (l - 1) // q, l)
        vp = dlog_mu_q(tate_pairing(q, T, P, l, pts), zeta, q, l)
        vq = dlog_mu_q(tate_pairing(q, T, Q, l, pts), zeta, q, l)
        rows.append((vp, vq, card))
    # Matrix M = [[v1p, v1q], [v2p, v2q]]
    a, b, c1 = rows[0]
    c, d, c2 = rows[1]
    det = (a * d - b * c) % q
    assert det != 0, f"Auxiliary pair ({l1},{l2}) is not transverse mod {q}!"
    inv_det = pow(det, q - 2, q)
    # Inverse M^{-1}: columns are P' and Q' in basis (P, Q)
    # M * [p1; p2] = [1; 0] => [p1; p2] = inv_det * [d; -c]
    # M * [q1; q2] = [0; 1] => [q1; q2] = inv_det * [-b; a]
    P_prime = ((d * inv_det) % q, (-c * inv_det) % q)
    Q_prime = ((-b * inv_det) % q, (a * inv_det) % q)
    return rows, P_prime, Q_prime


def run_experiment():
    t_start = time.time()
    table = build_manin_389_from_scratch()
    # Fix sign via anchor (5; 41, 61) -> -6
    if int(kurihara_pair_sum(41, 61, least_prim_root(41), least_prim_root(61), 5, table)) == 6:
        table = -table

    configs = [
        (5, (41, 61), 2_000_000, 35),
        (7, (113, 673), 10_000_000, 20),
        (11, (397, 991), 50_000_000, 8),
        (13, (131, 911), 100_000_000, 6),
    ]

    summary = {"curve": "389a1", "model": [0, 1, 1, -2, 0], "P": [0, 0], "Q": [1, 0], "results": {}}
    P_pt = (0, 0)
    Q_pt = (1, 0)

    for q, (l1, l2), X_q, ms_limit in configs:
        tq0 = time.time()
        aux_rows, Pp, Qp = compute_aux_dual_basis(l1, l2, q)
        primes = sieve_primes_congr1(X_q, q)
        flags = filter_split_candidates(primes, q)
        cand_primes = primes[flags == 1]

        t_filt = time.time() - tq0

        split_rows = []
        counts = {
            "total_split": 0,
            "v_r_minus_1_eq_1": 0,
            "v_r_minus_1_ge_2": 0,
            "rank2_transverse": 0,      # w_r != 0 (each H_{l_i,r} gives 1-D distinct line, spans dim 2)
            "rank1_collinear_fail": 0,  # v_P' != 0, v_Q' != 0, collinear -> H_{l1,r}+H_{l2,r} has dim 1 < 2
            "rank1_one_zero_span": 0,   # exactly one of v_P', v_Q' is 0 -> spans dim 2
            "rank0_both_zero_span": 0,  # both v_P'=v_Q'=0 -> spans dim 2
            "L2_span_dim2_total": 0,    # rank2 + rank1_one_zero + rank0
            "q2_subset_total": 0,
            "q2_subset_rank2": 0,
            "q2_subset_L2_span2": 0,
        }

        for r_np in cand_primes:
            r = int(r_np)
            if r == l1 or r == l2:
                continue
            card = exact_card_candidate(r, q)
            if card is None:
                continue
            shift_pts = random_points_on_E(r, count=45, start_x=2)
            basis = find_q_torsion_basis(r, q, card, shift_pts)
            if basis is None:
                continue
            T1, T2, e_val = basis
            g = least_prim_root(r)
            zeta = pow(g, (r - 1) // q, r)
            eps = dlog_mu_q(e_val, zeta, q, r)
            assert eps != 0

            vP = (
                dlog_mu_q(tate_pairing(q, T1, P_pt, r, shift_pts), zeta, q, r),
                dlog_mu_q(tate_pairing(q, T2, P_pt, r, shift_pts), zeta, q, r),
            )
            vQ = (
                dlog_mu_q(tate_pairing(q, T1, Q_pt, r, shift_pts), zeta, q, r),
                dlog_mu_q(tate_pairing(q, T2, Q_pt, r, shift_pts), zeta, q, r),
            )
            det_PQ = (vP[0] * vQ[1] - vP[1] * vQ[0]) % q
            w_sq = pow((det_PQ * pow(eps, q - 2, q)) % q, 2, q)

            # Dual-basis images v_P', v_Q' in F_q^2
            vPp = ((Pp[0] * vP[0] + Pp[1] * vQ[0]) % q, (Pp[0] * vP[1] + Pp[1] * vQ[1]) % q)
            vQp = ((Qp[0] * vP[0] + Qp[1] * vQ[0]) % q, (Qp[0] * vP[1] + Qp[1] * vQ[1]) % q)

            vq = 0
            tmp = r - 1
            while tmp % q == 0:
                vq += 1
                tmp //= q

            counts["total_split"] += 1
            if vq == 1:
                counts["v_r_minus_1_eq_1"] += 1
            else:
                counts["v_r_minus_1_ge_2"] += 1
                counts["q2_subset_total"] += 1

            if det_PQ != 0:
                status = "rank2_transverse"
                counts["rank2_transverse"] += 1
                counts["L2_span_dim2_total"] += 1
                if vq >= 2:
                    counts["q2_subset_rank2"] += 1
                    counts["q2_subset_L2_span2"] += 1
            else:
                p_zero = (vPp == (0, 0))
                q_zero = (vQp == (0, 0))
                if p_zero and q_zero:
                    status = "rank0_both_zero_span"
                    counts["rank0_both_zero_span"] += 1
                    counts["L2_span_dim2_total"] += 1
                    if vq >= 2:
                        counts["q2_subset_L2_span2"] += 1
                elif p_zero or q_zero:
                    status = "rank1_one_zero_span"
                    counts["rank1_one_zero_span"] += 1
                    counts["L2_span_dim2_total"] += 1
                    if vq >= 2:
                        counts["q2_subset_L2_span2"] += 1
                else:
                    status = "rank1_collinear_fail"
                    counts["rank1_collinear_fail"] += 1

            split_rows.append({
                "r": r,
                "g": g,
                "v_q_r_minus_1": vq,
                "card": card,
                "a_r": r + 1 - card,
                "w_sq_mod_q": w_sq,
                "vP": list(vP),
                "vQ": list(vQ),
                "vPp": list(vPp),
                "vQp": list(vQp),
                "status": status,
            })

        # Modular-symbol direct verification on bounded first `ms_limit` split primes:
        # (a) Literal Kurihara D(l1, r) mod q and D(l2, r) mod q (only when l_i * r <= 20,000,000 to stay fast!)
        # (b) Tame quadratic moment H_r mod q (for r <= 2,000,000)
        g1, g2 = least_prim_root(l1), least_prim_root(l2)
        ms_checks = []
        kur_checked = 0
        kur_nonzero = 0
        mt_v1_checked = 0
        mt_v1_match_m2 = 0
        mt_v1_nonzero_dep = 0
        mt_v2_checked = 0
        mt_v2_match_m2 = 0

        for row in split_rows[:ms_limit]:
            r = row["r"]
            gr = row["g"]
            w_sq = row["w_sq_mod_q"]
            vq = row["v_q_r_minus_1"]
            entry = {"r": r, "v_q": vq, "w_sq": w_sq, "status": row["status"]}

            # Literal Kurihara D(l_i, r) when conductor <= 10,000,000
            if max(l1, l2) * r <= 10_000_000:
                d1 = int(kurihara_pair_sum(l1, r, g1, gr, q, table))
                d2 = int(kurihara_pair_sum(l2, r, g2, gr, q, table))
                entry["D_l1_r"] = d1
                entry["D_l1_r_mod_q"] = d1 % q
                entry["D_l2_r"] = d2
                entry["D_l2_r_mod_q"] = d2 % q
                kur_checked += 2
                if d1 % q != 0:
                    kur_nonzero += 1
                if d2 % q != 0:
                    kur_nonzero += 1

            # Tame quadratic H_r when r <= 2,000,000
            if r <= 2_000_000:
                hr = int(mt_quad_sum(r, gr, q, table))
                hr_mod = hr % q
                pred = (-2 * w_sq) % q
                entry["H_r"] = hr
                entry["h_r_mod_q"] = hr_mod
                entry["pred_minus2_wsq"] = pred
                entry["matches_minus2_wsq"] = (hr_mod == pred)
                if vq == 1:
                    mt_v1_checked += 1
                    if hr_mod == pred:
                        mt_v1_match_m2 += 1
                    if w_sq == 0 and hr_mod != 0:
                        mt_v1_nonzero_dep += 1
                else:
                    mt_v2_checked += 1
                    if hr_mod == pred:
                        mt_v2_match_m2 += 1

            ms_checks.append(entry)

        N_tot = counts["total_split"]
        frac_L2_span2 = counts["L2_span_dim2_total"] / N_tot if N_tot else 0.0
        frac_rank2 = counts["rank2_transverse"] / N_tot if N_tot else 0.0
        theo_L2_span2 = 1.0 - (q - 1) * (q * q - 1) / (q ** 4)
        theo_rank2 = (1.0 - 1.0 / q) * (1.0 - 1.0 / (q * q))
        thresh_q2 = 1.0 / (q * q)

        tq = time.time() - tq0
        print(
            f"q={q:2d} (X={X_q:>11,d}, {tq:5.2f}s [filt {t_filt:4.2f}s]): "
            f"split={N_tot:3d} (v=1:{counts['v_r_minus_1_eq_1']:3d}, v>=2:{counts['v_r_minus_1_ge_2']:2d}) | "
            f"L2-span2={counts['L2_span_dim2_total']:3d}/{N_tot:3d} ({frac_L2_span2:.4f} vs theo {theo_L2_span2:.4f}) | "
            f"rank2(w!=0)={counts['rank2_transverse']:3d}/{N_tot:3d} ({frac_rank2:.4f} vs theo {theo_rank2:.4f}) | "
            f"q^-2={thresh_q2:.4f}",
            flush=True,
        )
        print(
            f"      breakdown: rank2={counts['rank2_transverse']}, collin_fail={counts['rank1_collinear_fail']}, "
            f"one_zero_span={counts['rank1_one_zero_span']}, both_zero_span={counts['rank0_both_zero_span']} | "
            f"MS: Kur={kur_nonzero}/{kur_checked} nonzero, "
            f"MT(v=1) match -2w^2={mt_v1_match_m2}/{mt_v1_checked}, "
            f"MT(v>=2) match -2w^2={mt_v2_match_m2}/{mt_v2_checked}",
            flush=True,
        )

        summary["results"][str(q)] = {
            "q": q,
            "X": X_q,
            "aux_pair": [l1, l2],
            "aux_local_rows": aux_rows,
            "dual_basis_Pp": list(Pp),
            "dual_basis_Qp": list(Qp),
            "elapsed_sec": round(tq, 3),
            "counts": counts,
            "observed_frac_L2_span2": round(frac_L2_span2, 6),
            "theoretical_frac_L2_span2": round(theo_L2_span2, 6),
            "observed_frac_rank2": round(frac_rank2, 6),
            "theoretical_frac_rank2": round(theo_rank2, 6),
            "threshold_q_inv_2": round(thresh_q2, 6),
            "threshold_q_inv_4": round(1.0 / (q ** 4), 8),
            "modular_symbol_checks_summary": {
                "kurihara_l_r_checked": kur_checked,
                "kurihara_l_r_nonzero": kur_nonzero,
                "mt_v1_checked": mt_v1_checked,
                "mt_v1_match_minus2_wsq": mt_v1_match_m2,
                "mt_v1_nonzero_on_dependent": mt_v1_nonzero_dep,
                "mt_v2_checked": mt_v2_checked,
                "mt_v2_match_minus2_wsq": mt_v2_match_m2,
            },
            "modular_symbol_checks": ms_checks,
            "split_primes": split_rows,
        }

    total_sec = time.time() - t_start
    summary["total_elapsed_sec"] = round(total_sec, 3)
    out_path = os.path.join(os.path.dirname(__file__), "split_prime_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved results to {out_path} (total {total_sec:.2f}s)")


if __name__ == "__main__":
    run_experiment()
