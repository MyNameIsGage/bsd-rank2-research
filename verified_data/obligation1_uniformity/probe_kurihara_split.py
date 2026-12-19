"""
Clean-room probe on E = 389a1 (y^2 + y = x^3 + x^2 - 2x, P=(0,0), Q=(1,0)):
1. Construct the level-389 plus Manin eigensymbol M^+(a/n) from scratch via
   P^1(Z/389Z), S, T, J relations, and Hecke operators T_2=-2, T_3=-2, T_5=-3.
2. Verify against known anchors (41,61) at q=5 and (113,673) at q=7.
3. Evaluate literal Kurihara derivatives delta_bar_{l_i * r} mod q AND
   quadratic Mazur-Tate moment h_r mod q on the first completely split primes r
   at q = 5 and q = 7 (both q || r-1 and q^2 | r-1).
"""
import math
import time
import numpy as np
from numba import njit

N_LEVEL = 389


def build_manin_389_from_scratch():
    """Construct the primitive integer plus eigensymbol on P^1(Z/389Z) from scratch."""
    # Cosets of P^1(Z/389Z): 0..388 represent (c:1) = (c,1), 389 represents (1:0)
    N = N_LEVEL
    n_sym = N + 1  # 390

    def p1_idx(c, d):
        c %= N
        d %= N
        if d == 0:
            return N
        return (c * pow(d, N - 2, N)) % N

    # Build sparse linear relations over Q (exact integer / modular arithmetic mod big prime P_MOD)
    # Wait: use exact modular linear algebra mod a large prime, then lift rational -> primitive int,
    # and VERIFY all exact integer S, T, J, and Hecke relations!
    P_MOD = 1000000007
    rows = []

    def add_rel(d):
        if any(v % P_MOD != 0 for v in d.values()):
            rows.append(d)

    # S = [0, -1; 1, 0]: (c:d)S = (d:-c), x + xS = 0
    for i in range(n_sym):
        c, d = (i, 1) if i < N else (1, 0)
        j = p1_idx(d, -c)
        rel = {}
        rel[i] = (rel.get(i, 0) + 1) % P_MOD
        rel[j] = (rel.get(j, 0) + 1) % P_MOD
        add_rel(rel)

    # T = [0, -1; 1, -1]: (c:d)T = (d: -c-d), x + xT + xT^2 = 0
    for i in range(n_sym):
        c, d = (i, 1) if i < N else (1, 0)
        c1, d1 = d % N, (-c - d) % N
        c2, d2 = d1 % N, (-c1 - d1) % N
        j1 = p1_idx(c1, d1)
        j2 = p1_idx(c2, d2)
        rel = {}
        for k in (i, j1, j2):
            rel[k] = (rel.get(k, 0) + 1) % P_MOD
        add_rel(rel)

    # Plus eigenspace J = [-1, 0; 0, 1]: (c:d)J = (-c:d), xJ = x (for plus symbol on {oo -> a/b})
    # Wait: M^+(-a/b) = M^+(a/b); under J: [-1,0;0,1] sends {0->oo} to {0->oo} and (c:d) -> (-c:d)
    # In dual Manin symbol convention (c:d) corresponds to {g(0) -> g(oo)} where g = [a,b;c,d] in SL2(Z):
    # J g J = [a,-b;-c,d] sends {0 -> oo} to {0 -> oo} with -b/d = -(b/d), so plus symbol satisfies (-c:d) = (c:d)
    for i in range(n_sym):
        c, d = (i, 1) if i < N else (1, 0)
        j = p1_idx(-c, d)
        if i != j:
            add_rel({i: 1, j: P_MOD - 1})

    # Heilbronn matrices for Hecke T_p on Manin symbols (Merel 1994)
    def heilbronn_merel(p):
        mats = []
        # a*d - b*c = p, a > b >= 0, d > c >= 0
        for a in range(1, p + 1):
            for d in range(1, p + 1):
                if a * d == p:
                    # b*c = 0
                    # b = 0, 0 <= c < d
                    for c in range(0, d):
                        mats.append((a, 0, c, d))
                    # c = 0, 0 < b < a
                    for b in range(1, a):
                        mats.append((a, b, 0, d))
                elif a * d > p:
                    rem = a * d - p
                    # b*c = rem, 1 <= b < a, 1 <= c < d
                    for b in range(1, a):
                        if rem % b == 0:
                            c = rem // b
                            if 1 <= c < d:
                                mats.append((a, b, c, d))
        return mats

    # Point counts on E: y^2 + y = x^3 + x^2 - 2x for small primes
    def ap_small(p):
        cnt = 1  # infinity
        for x in range(p):
            rhs = (x * x * x + x * x - 2 * x) % p
            for y in range(p):
                if (y * y + y - rhs) % p == 0:
                    cnt += 1
        return p + 1 - cnt

    # Add Hecke relations (T_p - a_p) = 0 on dual (functional) space:
    # For a functional M on Manin symbols, (T_p M)(c:d) = sum_{g in H_p} M((c,d)*g) = a_p M(c:d)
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

    # Also enforce cuspidal boundary = 0: for prime level 389 there are 2 cusps (0 and oo),
    # and the boundary map on Manin symbols is (c:d) -> [b/d] - [a/c] which is 0 iff (c:d) doesn't connect 0 and oo.
    # For weight-2 Eisenstein series at level 389, a_2 = 3, a_3 = 4, whereas E has a_2 = -2, a_3 = -2,
    # so the Hecke equations ALREADY kill the Eisenstein space!

    # Gaussian elimination mod P_MOD to find nullspace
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
    assert len(free_cols) == 1, f"Expected 1-dim eigenspace, got {len(free_cols)}"
    fc = free_cols[0]
    vec = [0] * n_sym
    vec[fc] = 1
    for col in sorted(pivots.keys(), reverse=True):
        s = 0
        for k, v in pivots[col].items():
            if k != col:
                s = (s + v * vec[k]) % P_MOD
        vec[col] = (-s) % P_MOD

    # Rational reconstruction / small-integer scaling: find smallest multiplier making all entries small signed ints
    # Since the symbol is known to be integral, try scaling so vec[fc] is small, actually vec[fc] might be 1 or 2 etc.
    # Check ratios via LLL/rational reconstruction mod P_MOD
    def rat_recon(a, m):
        # Extended Euclidean algorithm for a/1 mod m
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

    # Verify EXACT integer S, T, J, and Hecke T_2, T_3, T_5, T_7, T_11 relations!
    for i in range(n_sym):
        c, d = (i, 1) if i < N else (1, 0)
        assert ints[i] + ints[p1_idx(d, -c)] == 0, "S relation failed"
        c1, d1 = d % N, (-c - d) % N
        c2, d2 = d1 % N, (-c1 - d1) % N
        assert ints[i] + ints[p1_idx(c1, d1)] + ints[p1_idx(c2, d2)] == 0, "T relation failed"
        assert ints[i] == ints[p1_idx(-c, d)], "J relation failed"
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
            assert s == ap * ints[i], f"Hecke T_{p} failed at {i}"

    # Fix global sign via quadratic twist L(E^{-7}, 1) or L(E^{5}, 1) > 0:
    # Actually let's check sign via D=5 twist: sum_{a=1}^4 (a/5) M^+(a/5) > 0 (since chi_5 is even and L(E^5, 1) > 0? Wait: check L(E^5, 1)!)
    # Even simpler: check the modular symbol {oo -> a/b} evaluation first
    arr = np.array(ints, dtype=np.int64)
    return arr


@njit
def eval_ms_plus(a, b, table):
    """Evaluate M^+({oo -> a/b}) using continued fractions (Manin trick).
    Wait: {oo -> a/b} = - {a/b -> oo}. Standard modular symbol expansion:
    Let p_{-2}=0, p_{-1}=1; q_{-2}=1, q_{-1}=0; continued fraction of a/b gives
    convergents p_k/q_k with p_k q_{k-1} - p_{k-1} q_k = (-1)^{k-1}.
    Unimodular path {oo -> a/b} = sum_{k=0}^m {p_{k-1}/q_{k-1} -> p_k/q_k}.
    For matrix g_k = [[p_k, (-1)^{k-1} p_{k-1}], [q_k, (-1)^{k-1} q_{k-1}]] in SL2(Z):
    g_k(oo) = p_k/q_k, g_k(0) = p_{k-1}/q_{k-1}, so {g_k(0) -> g_k(oo)} = (q_k : (-1)^{k-1} q_{k-1})!
    Wait: since table is EVEN (J-invariant: (-c:d) = (c:d)), the (-1)^{k-1} sign in the coset
    does NOT change (c:d)! Let's keep track carefully of the orientation sign!
    Wait: g_k = [[p_k, p_{k-1}], [q_k, q_{k-1}]] has det = (-1)^{k-1}.
    If det = +1: g_k in SL2(Z) sends 0 -> p_{k-1}/q_{k-1} and oo -> p_k/q_k, so {p_{k-1}/q_{k-1} -> p_k/q_k} = [q_k : q_{k-1}].
    If det = -1: h_k = [[p_k, -p_{k-1}], [q_k, -q_{k-1}]] in SL2(Z) sends 0 -> p_{k-1}/q_{k-1} and oo -> p_k/q_k,
    so {p_{k-1}/q_{k-1} -> p_k/q_k} = [q_k : -q_{k-1}] = [q_k : q_{k-1}] (by J-invariance!).
    Let's verify this convention directly!
    """
    N = 389
    a = a % b
    if a == 0:
        return 0
    # Euclidean algorithm for b/a -> convergents of a/b
    # Start: p_{-1}=1, q_{-1}=0 (oo); p_0=0, q_0=1 (0/1) -> step 0 is {oo -> 0} = 0
    # Wait: p_{-2}=0, p_{-1}=1; q_{-2}=1, q_{-1}=0.
    # For a/b with 0 < a < b:
    # q_{-1} = 0, q_0 = 1; first quotient is 0 (0/1), then regular CF of b/a.
    # Actually standard Cremona trick:
    # Put r0 = b, r1 = a; q0 = 0, q1 = 1? No, track denominators q_k of convergents of a/b:
    # a_0 = 0: p_0 = 0, q_0 = 1. (from oo = 1/0 to 0/1: {oo -> 0} = -(0 -> oo) = -(0:1))
    # Then b = a_1 * a + r_2 -> p_1 = 1, q_1 = a_1 ...
    # Let's track c_prev = 0, c_curr = 1 (denominators q_{-1}=0, q_0=1):
    # Actually {oo -> 0/1} = -M^+(0:1) = 0? Wait: M^+(0:1) = M^+({0 -> oo}) = L(E,1)/Omega = 0!
    q_prev = 0
    q_curr = 1
    total = 0
    # First edge {1/0 -> 0/1} = -{0/1 -> 1/0} = -table[0:1] = -table[0] (which is 0 here since L(E,1)=0)
    total -= table[0]
    r_prev = b
    r_curr = a
    while r_curr > 0:
        quot = r_prev // r_curr
        r_next = r_prev - quot * r_curr
        q_next = quot * q_curr + q_prev
        # Edge {p_curr/q_curr -> p_next/q_next} corresponds to Manin symbol (q_next : q_curr)
        c = q_next % N
        d = q_curr % N
        if d == 0:
            idx = N
        else:
            # modular inverse of d mod 389
            # Fermat: d^387 mod 389
            inv = 1
            base = d
            exp = 387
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
def kurihara_pair_sum(l1, l2, g1, g2, q, table):
    """Compute D_{l1*l2} = sum_{a in (Z/l1*l2)^*} j1(a)*j2(a)*M^+(a/(l1*l2))
    where j_i(a) = log_{g_i}(a mod l_i) reduced mod q into [0, q-1]."""
    # Build discrete log tables mod q
    log1 = np.empty(l1, dtype=np.int64)
    log1[0] = -1
    cur = 1
    for e in range(l1 - 1):
        log1[cur] = e % q
        cur = (cur * g1) % l1

    log2 = np.empty(l2, dtype=np.int64)
    log2[0] = -1
    cur = 1
    for e in range(l2 - 1):
        log2[cur] = e % q
        cur = (cur * g2) % l2

    n = l1 * l2
    total = 0
    for a in range(1, n):
        r1 = a % l1
        if r1 == 0:
            continue
        r2 = a % l2
        if r2 == 0:
            continue
        w = log1[r1] * log2[r2]
        if w == 0:
            continue
        total += w * eval_ms_plus(a, n, table)
    return total


@njit
def mt_quad_sum(r, g, q, table):
    """Compute H_r = sum_{a=1}^{r-1} binom((-log_g(a)) mod q, 2) * M^+(a/r)."""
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
        if w == 0:
            continue
        total += w * eval_ms_plus(a, r, table)
    return total


def least_prim_root(p):
    # factor p - 1
    m = p - 1
    facs = []
    d = 2
    tmp = m
    while d * d <= tmp:
        if tmp % d == 0:
            facs.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        facs.append(tmp)
    for g in range(2, p):
        if all(pow(g, m // f, p) != 1 for f in facs):
            return g
    raise RuntimeError("No primitive root")


@njit
def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    res = 1
    e = (p - 1) // 2
    base = a
    while e > 0:
        if e & 1:
            res = (res * base) % p
        base = (base * base) % p
        e >>= 1
    return 1 if res == 1 else -1


@njit
def ec_add(x1, y1, inf1, x2, y2, inf2, p):
    # E: y^2 + y = x^3 + x^2 - 2x over F_p (p >= 5)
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
    # inv of den mod p
    inv = 1
    base = den
    e = p - 2
    while e > 0:
        if e & 1:
            inv = (inv * base) % p
        base = (base * base) % p
        e >>= 1
    lam = (num * inv) % p
    x3 = (lam * lam - 1 - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1 - 1) % p
    return x3, y3, False


@njit
def ec_mul(k, x, y, inf, p):
    rx, ry, rinf = 0, 0, True
    bx, by, binf = x, y, inf
    while k > 0:
        if k & 1:
            rx, ry, rinf = ec_add(rx, ry, rinf, bx, by, binf, p)
        bx, by, binf = ec_add(bx, by, binf, bx, by, binf, p)
        k >>= 1
    return rx, ry, rinf


@njit
def count_points_ec(p):
    # Count #E(F_p) via Legendre symbols of 4x^3 + 4x^2 - 8x + 1
    # y^2 + y = f(x) <=> (2y+1)^2 = 4f(x) + 1
    total = p + 1
    for x in range(p):
        d = (4 * x * x * x + 4 * x * x - 8 * x + 1) % p
        if d != 0:
            # Euler criterion
            res = 1
            base = d
            e = (p - 1) // 2
            while e > 0:
                if e & 1:
                    res = (res * base) % p
                base = (base * base) % p
                e >>= 1
            if res == 1:
                total += 1
            else:
                total -= 1
    return total


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def is_full_q_torsion(r, q, card):
    """Check if E(F_r)[q] == (Z/q)^2 by checking whether m = card // q annihilates random points.
    Actually if E(F_r) ~ Z/d1 x Z/d2 with d2 | d1, then E[q] = (Z/q)^2 iff q | d2,
    which is equivalent to: every point in E(F_r) is killed by card // q!"""
    if card % (q * q) != 0:
        return False
    m = card // q
    # Test 25 deterministic x values -> probability of false positive if cyclic is <= (1/q)^25 < 10^-17
    # Even better: also check 100% by finding 2 independent q-torsion points!
    tested = 0
    for x in range(r):
        disc = (4 * x * x * x + 4 * x * x - 8 * x + 1) % r
        if disc == 0:
            y = (-pow(2, r - 2, r)) % r
        elif pow(disc, (r - 1) // 2, r) == 1:
            # Tonelli-Shanks or simple if needed; use pow for r%4==3 else TS
            # Quick TS
            s_val = tonelli_shanks(disc, r)
            y = ((s_val - 1) * pow(2, r - 2, r)) % r
        else:
            continue
        rx, ry, rinf = ec_mul(m, x, y, False, r)
        if not rinf:
            return False
        tested += 1
        if tested >= 30:
            break
    return True


def tonelli_shanks(n, p):
    if n % p == 0:
        return 0
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    Q = p - 1
    S = 0
    while Q % 2 == 0:
        Q //= 2
        S += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    M = S
    c = pow(z, Q, p)
    t = pow(n, Q, p)
    R = pow(n, (Q + 1) // 2, p)
    while t != 1:
        i = 1
        tmp = (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (M - i - 1), p)
        M = i
        c = (b * b) % p
        t = (t * c) % p
        R = (R * b) % p
    return R


def main():
    t0 = time.time()
    table = build_manin_389_from_scratch()
    print(f"Built 389a1 plus Manin table from scratch in {time.time()-t0:.2f}s; min={table.min()}, max={table.max()}, table[0]={table[0]}")

    # Check sign against anchor (5; 41, 61) -> expected -6 (up to sign, orient so it's -6)
    d_5_41_61 = int(kurihara_pair_sum(41, 61, least_prim_root(41), least_prim_root(61), 5, table))
    if d_5_41_61 == 6:
        table = -table
        d_5_41_61 = -d_5_41_61
    print(f"Anchor (5; 41, 61): D = {d_5_41_61} (expected -6)")
    d_7_113_673 = int(kurihara_pair_sum(113, 673, least_prim_root(113), least_prim_root(673), 7, table))
    d_7_113_281 = int(kurihara_pair_sum(113, 281, least_prim_root(113), least_prim_root(281), 7, table))
    print(f"Anchor (7; 113, 673): D = {d_7_113_673} (expected 1668)")
    print(f"Anchor (7; 113, 281): D = {d_7_113_281} (expected -2730)")

    # Now probe completely split primes r at q = 5 (with A_5 = (41, 61)) and q = 7 (with A_7 = (113, 673))
    for q, (l1, l2), rmax in [(5, (41, 61), 20000), (7, (113, 673), 50000)]:
        g1, g2 = least_prim_root(l1), least_prim_root(l2)
        print(f"\n=== Probe q={q}, A=({l1},{l2}), split primes r <= {rmax} ===")
        cnt = 0
        for r in range(2 * q + 1, rmax + 1, 2 * q):
            if r == 389 or not is_prime(r):
                continue
            card = count_points_ec(r)
            if card % (q * q) != 0:
                continue
            if not is_full_q_torsion(r, q, card):
                continue
            gr = least_prim_root(r)
            d1 = int(kurihara_pair_sum(l1, r, g1, gr, q, table))
            d2 = int(kurihara_pair_sum(l2, r, g2, gr, q, table))
            hr = int(mt_quad_sum(r, gr, q, table))
            vq = 0
            tmp = r - 1
            while tmp % q == 0:
                vq += 1
                tmp //= q
            print(f"  r={r:6d} (v_q(r-1)={vq}, card={card:6d}): D(l1,r)={d1:8d} (mod q={d1%q}), D(l2,r)={d2:8d} (mod q={d2%q}), H_r={hr:8d} (mod q={hr%q})")
            cnt += 1
            if cnt >= 12:
                break
    print(f"\nTotal time: {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
