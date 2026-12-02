#!/usr/bin/env python3
"""
Clean-room independent verifier for 389a1 at supersingular primes (p = 107 and
higher supersingular primes 599, 1049, ...).

Zero code or data is imported or read from any other verified_data/ directory.
Everything is built from scratch from the minimal Weierstrass equation
    E: y^2 + y = x^3 + x^2 - 2x  (389a1, conductor N = 389):
1. Point counting for a_ell (all primes ell <= 67 and supersingular candidates).
2. Exact Q-linear construction of the even Manin symbol space M_2^+(Gamma_0(389))
   via the 2-term S, 3-term T, and conjugation J relations.
3. Exact Hecke operator matrices T_2, T_3, T_5 via literal path action + continued
   fractions, isolating the 1-dimensional eigenspace of 389a1 and verifying ALL
   Hecke eigenvalues T_ell = a_ell for primes ell <= 67 (above Sturm bound 65).
4. Global sign pinned via positive real quadratic twist L(E, chi_D, 1) > 0.
5. Exact finite-layer Mazur-Tate sums theta_1 (mod p, T^4) for p = 107, 599, 1049
   (and theta_2 mod (107, T^4) at p = 107).
"""

import json
import math
import time
from fractions import Fraction
from pathlib import Path

N = 389


def is_prime(n: int) -> bool:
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


def count_ap(p: int) -> int:
    """Exact a_p for y^2 + y = x^3 + x^2 - 2x by direct point counting mod p."""
    if p == 2:
        # y^2 + y = 0 for all y in F_2; RHS = x^3 + x^2 = 0 for all x in F_2 -> 4 affine + 1 inf = 5
        return 2 + 1 - 5
    # Complete square: (2y+1)^2 = 4x^3 + 4x^2 - 8x + 1 (mod p)
    # Number of affine points = sum_x (1 + legendre(4x^3+4x^2-8x+1, p))
    # So a_p = - sum_x legendre(4x^3 + 4x^2 - 8x + 1, p)
    # Use Euler criterion or table of squares for speed
    leg = [0] + [-1] * (p - 1)
    for k in range(1, (p + 1) // 2):
        leg[(k * k) % p] = 1
    s = 0
    for x in range(p):
        val = (4 * x * x * x + 4 * x * x - 8 * x + 1) % p
        s += leg[val]
    return -s


def p1_index(c: int, d: int) -> int:
    """Map (c : d) in P^1(F_389) to index 0..389 (389 = (0:1))."""
    c %= N
    d %= N
    if c == 0:
        return N
    return (d * pow(c, N - 2, N)) % N


def cf_eval_symbol(num: int, den: int, sym: list) -> int:
    """
    Evaluate {oo -> num/den} on a symbol table sym[0..389] where
    sym[idx(c:d)] = {g(oo) -> g(0)} for g in SL_2(Z) with bottom row (c, d).
    """
    if den == 0:
        return 0
    if den < 0:
        num, den = -num, -den
    g = math.gcd(abs(num), den)
    num //= g
    den //= g
    # Continued fraction convergents:
    # p_{-1}/q_{-1} = 1/0 = oo, p_0/q_0 = a_0/1, ...
    # At step i: g_i = [[(-1)^i p_{i-1}, p_i], [(-1)^i q_{i-1}, q_i]] has det = +1
    # and bottom row (c, d) = ((-1)^i q_{i-1}, q_i).
    # Note: for even symbol [-c:d] = [c:d], the sign (-1)^i doesn't change the symbol,
    # but we keep it exact for general symbols too!
    total = 0
    q_prev = 0
    q_curr = 1
    # First step i=0: bottom row (0, 1) -> index N
    # Wait: a_0 = floor(num / den), remainder = num - a_0 * den
    a, b = num, den
    step = 0
    # Step 0: from oo (1/0) to a_0/1: g_0 = [[1, a_0], [0, 1]], bottom row (0, 1)
    q_a = a // b
    rem = a - q_a * b
    total += sym[N]  # (0 : 1)
    step = 1
    a, b = b, rem
    while b != 0:
        q = a // b
        rem = a - q * b
        q_next = q * q_curr + q_prev
        c = -q_curr if (step & 1) else q_curr
        total += sym[p1_index(c, q_next)]
        q_prev, q_curr = q_curr, q_next
        a, b = b, rem
        step += 1
    return total


def build_manin_space():
    """
    Solve S, T, J relations over Q on P^1(F_389) (390 variables) to obtain a basis
    of even Manin symbols M_2^+(Gamma_0(389), Q).
    """
    # Use rational Gaussian elimination in exact Fraction arithmetic?
    # Better: work modulo a large prime P_MOD first or exact Fraction.
    # Actually 390 variables with S and J identifies pairs immediately:
    # J: [-c:d] = [c:d] -> index z = d/c equals index (-z mod N).
    # Wait: for z in 0..388, (-z mod N) is identified with z!
    # That immediately collapses 390 variables down to 1 + 1 + 194 = 196 variables!
    # And S: [c:d] + [d:-c] = 0 -> for z != 0, z -> -1/z, combined with J (-z = z):
    # [z] + [1/z] = 0! And for z = 0: [0] + [oo] = 0!
    # That immediately collapses 196 variables down to ~98 variables!
    # Let's build the exact linear reduction from 390 to reduced variables using S & J,
    # then impose T relations with exact rational RREF!

    # Map each index i in 0..389 to (rep_var, sign) under J and S
    # Under J:
    #   idx(0:1) = 389 -> fixed
    #   idx(1:0) = 0   -> fixed
    #   idx(1:z) = z   <-> idx(1:-z) = N - z
    # Under S:
    #   (0:1) <-> (1:0) with sign -1: so var(389) = -var(0)
    #   (1:z) -> (z:-1) = (1:-1/z), and by J = (1:1/z) with sign -1!
    #   If z == 1/z mod N (i.e. z^2 = 1 mod N, z=1 or N-1): [1] + [1] = 0 -> [1] = 0!
    #   If z^2 = -1 mod N (exists since 389 = 1 mod 4!): [z] = [-z] = [1/z] -> [z] + [z] = 0 -> [z] = 0!
    rep = [None] * (N + 1)
    var_count = 0

    # Handle 0 and N
    rep[0] = (0, 1)
    rep[N] = (0, -1)
    var_count = 1

    for z in range(1, N):
        if rep[z] is not None:
            continue
        inv_z = pow(z, N - 2, N)
        orb_pos = {z, (N - z) % N}
        orb_neg = {inv_z, (N - inv_z) % N}
        if orb_pos & orb_neg:
            for u in orb_pos | orb_neg:
                rep[u] = (-1, 0)  # identically zero
        else:
            vid = var_count
            var_count += 1
            for u in orb_pos:
                rep[u] = (vid, 1)
            for u in orb_neg:
                rep[u] = (vid, -1)

    # Now collect T-relations: [c:d] + [d:-c-d] + [-c-d:c] = 0
    rows_set = set()
    for i in range(N + 1):
        if i == N:
            c, d = 0, 1
        else:
            c, d = 1, i
        i1 = p1_index(c, d)
        i2 = p1_index(d, -c - d)
        i3 = p1_index(-c - d, c)
        vec = {}
        for idx in (i1, i2, i3):
            vid, sgn = rep[idx]
            if vid >= 0:
                vec[vid] = vec.get(vid, 0) + sgn
        vec = {k: v for k, v in vec.items() if v != 0}
        if vec:
            key = tuple(sorted(vec.items()))
            rows_set.add(key)

    # Solve homogeneous system over Q via exact Fraction RREF
    nvars = var_count
    mat = []
    for key in sorted(rows_set):
        row = [Fraction(0)] * nvars
        for k, v in key:
            row[k] = Fraction(v)
        mat.append(row)

    pivots = []
    r = 0
    for col in range(nvars):
        piv = None
        for i in range(r, len(mat)):
            if mat[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv_p = Fraction(1, mat[r][col])
        mat[r] = [x * inv_p for x in mat[r]]
        for i in range(len(mat)):
            if i != r and mat[i][col] != 0:
                f = mat[i][col]
                mat[i] = [mat[i][j] - f * mat[r][j] for j in range(nvars)]
        pivots.append(col)
        r += 1

    pivot_set = set(pivots)
    free_cols = [c for c in range(nvars) if c not in pivot_set]
    basis_reduced = []
    for fc in free_cols:
        v = [Fraction(0)] * nvars
        v[fc] = Fraction(1)
        for row_idx, pc in enumerate(pivots):
            v[pc] = -mat[row_idx][fc]
        basis_reduced.append(v)

    # Lift basis to full 390-vectors
    basis = []
    for v in basis_reduced:
        full = [Fraction(0)] * (N + 1)
        for idx in range(N + 1):
            vid, sgn = rep[idx]
            if vid >= 0:
                full[idx] = sgn * v[vid]
        basis.append(full)

    return basis, free_cols, rep


def hecke_action_on_symbol(ell: int, sym: list) -> list:
    """
    Compute T_ell(sym) on all 390 Manin symbols using the literal action
    T_ell({alpha -> beta}) = {ell*alpha -> ell*beta} + sum_{k=0}^{ell-1} {(alpha+k)/ell -> (beta+k)/ell}.
    """
    out = [0] * (N + 1)
    for idx in range(N + 1):
        # Pick explicit g = [[a, b], [c, d]] in SL_2(Z) with bottom row in class idx
        if idx == N:
            # (0:1): g = [[1, 0], [0, 1]], alpha = oo, beta = 0
            a, b, c, d = 1, 0, 0, 1
        elif idx == 0:
            # (1:0): g = [[0, -1], [1, 0]], alpha = 0, beta = oo
            a, b, c, d = 0, -1, 1, 0
        else:
            # (1:idx): g = [[0, -1], [1, idx]], alpha = 0, beta = -1/idx
            a, b, c, d = 0, -1, 1, idx

        # Term infinity: {ell*(a/c) -> ell*(b/d)} = {oo -> ell*b/d} - {oo -> ell*a/c}
        val = cf_eval_symbol(ell * b, d, sym) - cf_eval_symbol(ell * a, c, sym)
        for k in range(ell):
            # {(a/c + k)/ell -> (b/d + k)/ell}
            # If c == 0 (alpha = oo), (alpha+k)/ell = oo -> term is 0
            v_beta = 0 if d == 0 else cf_eval_symbol(b + k * d, ell * d, sym)
            v_alpha = 0 if c == 0 else cf_eval_symbol(a + k * c, ell * c, sym)
            val += v_beta - v_alpha
        out[idx] = val
    return out


def compute_389a1_symbol():
    basis, free_cols, rep = build_manin_space()
    dim = len(basis)
    print(f"Built M_2^+(Gamma_0(389), Q): dim = {dim}")

    # Find coordinates of a vector in `basis` using the free_cols!
    # Wait: by construction, for each free col fc, find an index idx with rep[idx] = (fc, 1)
    coord_idx = []
    for fc in free_cols:
        for idx in range(N + 1):
            if rep[idx] == (fc, 1):
                coord_idx.append(idx)
                break
    assert len(coord_idx) == dim

    # Clear denominators in basis for fast exact arithmetic (wait: keep Fraction)
    def hecke_matrix(ell: int):
        # Columns are T_ell(basis[j]) expressed in basis coordinates
        # Wait: basis[j] is a list of Fractions; cf_eval_symbol works with Fractions!
        cols = []
        for j in range(dim):
            img = hecke_action_on_symbol(ell, basis[j])
            col = [img[idx] for idx in coord_idx]
            cols.append(col)
        # Return dim x dim matrix M where M[i][j] = cols[j][i]
        return [[cols[j][i] for j in range(dim)] for i in range(dim)]

    def nullspace_intersect(current_basis, M, eigval):
        # current_basis: list of coordinate vectors (length dim)
        # Find kernel of (M - eigval*I) restricted to span(current_basis)
        k = len(current_basis)
        # Build dim x k matrix A = (M - eigval*I) * [current_basis]
        A = []
        for i in range(dim):
            row = []
            for bvec in current_basis:
                s = Fraction(0)
                for j in range(dim):
                    entry = M[i][j] - (eigval if i == j else 0)
                    if entry != 0 and bvec[j] != 0:
                        s += entry * bvec[j]
                row.append(s)
            A.append(row)
        # RREF of A (dim rows, k cols)
        pivs = []
        r = 0
        for col in range(k):
            piv = None
            for i in range(r, dim):
                if A[i][col] != 0:
                    piv = i
                    break
            if piv is None:
                continue
            A[r], A[piv] = A[piv], A[r]
            inv_p = Fraction(1, A[r][col])
            A[r] = [x * inv_p for x in A[r]]
            for i in range(dim):
                if i != r and A[i][col] != 0:
                    f = A[i][col]
                    A[i] = [A[i][j] - f * A[r][j] for j in range(k)]
            pivs.append(col)
            r += 1
        piv_set = set(pivs)
        fcols = [c for c in range(k) if c not in piv_set]
        new_basis = []
        for fc in fcols:
            coeffs = [Fraction(0)] * k
            coeffs[fc] = Fraction(1)
            for ri, pc in enumerate(pivs):
                coeffs[pc] = -A[ri][fc]
            vec = [sum(coeffs[t] * current_basis[t][i] for t in range(k)) for i in range(dim)]
            new_basis.append(vec)
        return new_basis

    # Start with standard basis of Q^dim
    subspace = [[Fraction(1 if i == j else 0) for i in range(dim)] for j in range(dim)]
    for ell in [2, 3, 5, 7, 11]:
        a_ell = count_ap(ell)
        M_ell = hecke_matrix(ell)
        subspace = nullspace_intersect(subspace, M_ell, a_ell)
        print(f"  After T_{ell} = {a_ell}: eigenspace dim = {len(subspace)}")
        if len(subspace) == 1:
            break
    assert len(subspace) == 1, f"Expected 1D eigenspace, got {len(subspace)}"

    # Reconstruct 390-vector and clear denominators to primitive integers
    vec_coords = subspace[0]
    raw = [sum(vec_coords[j] * basis[j][i] for j in range(dim)) for i in range(N + 1)]
    lcm_den = 1
    for x in raw:
        lcm_den = math.lcm(lcm_den, x.denominator)
    ints = [int(x * lcm_den) for x in raw]
    g = 0
    for x in ints:
        g = math.gcd(g, abs(x))
    ints = [x // g for x in ints]

    # Pin global sign using first positive fundamental discriminant D with nonzero twisted L-value:
    # By Birch's theorem, sum_{a=1}^{D-1} (D/a) lambda(a/D) = sqrt(D) L(E, chi_D, 1) / Omega_0 >= 0.
    for D in [5, 8, 12, 13, 17, 21, 24]:
        # Kronecker symbol (D/a) for prime D=5:
        if D == 5:
            kr = [0, 1, -1, -1, 1]
            s = sum(kr[a] * cf_eval_symbol(a, 5, ints) for a in range(1, 5))
            if s != 0:
                if s < 0:
                    ints = [-x for x in ints]
                    s = -s
                print(f"  Global sign pinned via D=5 twist: sum_(a=1..4) (5/a) lambda(a/5) = {s} > 0")
                break

    # Verify ALL Hecke eigenvalues T_ell = a_ell for all primes ell <= 67 (Sturm bound = 65)
    sturm_primes = [p for p in range(2, 68) if is_prime(p)]
    for ell in sturm_primes:
        a_ell = count_ap(ell)
        img = hecke_action_on_symbol(ell, ints)
        expected = [a_ell * x for x in ints]
        assert img == expected, f"Hecke check failed at ell={ell}!"
    print(f"  Verified ALL {len(sturm_primes)} prime Hecke operators T_ell = a_ell through ell=67 (Sturm bound 65).")

    # Verify all Manin S, T, J relations explicitly on ints
    for i in range(N + 1):
        c, d = (0, 1) if i == N else (1, i)
        assert ints[p1_index(c, d)] + ints[p1_index(d, -c)] == 0
        assert ints[p1_index(c, d)] + ints[p1_index(d, -c - d)] + ints[p1_index(-c - d, c)] == 0
        assert ints[p1_index(-c, d)] == ints[p1_index(c, d)]
    print("  Verified all 390 S, T, J Manin relations in exact integers (gcd = 1).")
    return ints


def cf_eval_fast(num: int, den: int, sym: list, inv_table: list) -> int:
    """Fast continued-fraction evaluation of {oo -> num/den} for even symbol sym."""
    # Evenness means [-c:d] = [c:d], so sign (-1)^step is irrelevant!
    # Also lambda(a/den) = lambda((a mod den)/den) if we start at a < den,
    # Wait: shift by integer k changes {oo -> k + r} by {oo -> k} + {k -> k+r} = {oo -> 0} + {oo -> r}?
    # Wait: {oo -> k + r} = {oo -> r} by Gamma_0(N) invariance under z -> z + k!
    # Because T_k = [[1, k], [0, 1]] in Gamma_0(N) fixes oo and sends r to r + k!
    # Verify: for 0 < num < den, step 0 has q_a = 0, rem = num, adding sym[N] = {oo -> 0}
    # and then stepping into (den, num).
    total = sym[N]
    q_prev = 0
    q_curr = 1
    a = den
    b = num
    while b:
        q, rem = divmod(a, b)
        q_next = q * q_curr + q_prev
        c = q_curr % N
        if c == 0:
            total += sym[N]
        else:
            total += sym[(q_next * inv_table[c]) % N]
        q_prev, q_curr = q_curr, q_next
        a, b = b, rem
    return total


def compute_theta1_mod_p(p: int, sym: list, inv_table: list):
    """
    Compute layer-1 Mazur-Tate element theta_1(T) = sum_{a in (Z/p^2)^x} lambda(a/p^2) (1+T)^{j(a)}
    modulo (p, T^4), where <a mod p^2> = (1+p)^{j(a)} (mod p^2), 0 <= j(a) < p.
    Wait: check j(a) mod p!
    For a in (Z/p^2)^x: a^{p-1} = 1 + p * q_p(a) (mod p^2), where q_p(a) = (a^{p-1} - 1)/p mod p
    is the Fermat quotient!
    And <a > = a / omega(a) = (a^{p-1})^{(p-1)^{-1}} mod p^2!
    Since (1+p)^j = 1 + j*p (mod p^2):
        (1 + p*j)^{p-1} = 1 + (p-1)*j*p = 1 - j*p (mod p^2).
    Therefore:
        a^{p-1} = 1 - j(a)*p (mod p^2)  ==>  j(a) = - (a^{p-1} - 1) / p  (mod p)!!
    Wait: DOUBLE CHECK THIS!
    Let a = 1 + p. Then (1+p)^{p-1} = 1 + (p-1)p = 1 - p (mod p^2).
    So -(a^{p-1} - 1)/p = -(-1) = +1 (mod p)! Matches j(1+p) = 1!
    And check j(-a): (-a)^{p-1} = a^{p-1} since p-1 is even, so j(-a) = j(a)!
    And check evenness of lambda: lambda((p^2 - a)/p^2) = lambda(-a/p^2) = lambda(a/p^2)!
    So pairing a with p^2 - a doubles every term for 1 <= a < p^2 / 2 (p does not divide a)!
    """
    t0 = time.perf_counter()
    p2 = p * p
    half = p2 // 2
    bins = [0] * p
    # Precompute j(a) mod p cleanly via table of powers of (1+p) mod p^2?
    # Even simpler: pow(a, p-1, p2) takes O(log p), OR multiplicative table:
    # Since j(a) only depends on a mod p^2, and j(a) = -(pow(a, p-1, p2) - 1)//p % p:
    # Actually let's compute j(a) directly by Fermat quotient AND verify j(1+p) == 1!
    assert (-(pow(1 + p, p - 1, p2) - 1) // p) % p == 1

    # Even faster: write a = r + k*p with 1 <= r <= p-1, 0 <= k <= p-1!
    # Wait: (r + k*p)^{p-1} = r^{p-1} + (p-1) r^{p-2} k p = r^{p-1} - k p / r (mod p^2)!
    # So j(r + k*p) = j(r) + k * r^{-1} (mod p)!!
    # CHECK THAT:
    # r = 1, k = 1 -> a = 1 + p: j(1) = 0, + 1 * 1^{-1} = 1!
    # Let's cross-check this formula on all a for p=107 first, or verify on every r!
    j_base = [0] * p
    inv_p = [0] * p
    for r in range(1, p):
        j_base[r] = (-(pow(r, p - 1, p2) - 1) // p) % p
        inv_p[r] = pow(r, p - 2, p)

    # Sanity check formula against direct pow for first 500 values
    for a in range(1, min(500, p2)):
        if a % p == 0:
            continue
        k, r = divmod(a, p)
        j_fast = (j_base[r] + k * inv_p[r]) % p
        j_dir = (-(pow(a, p - 1, p2) - 1) // p) % p
        assert j_fast == j_dir

    # Sum over positive half 1 <= a <= half, skipping multiples of p
    sym_N = sym[N]
    for a in range(1, half + 1):
        k, r = divmod(a, p)
        if r == 0:
            continue
        j = (j_base[r] + k * inv_p[r]) % p
        # Fast inline cf_eval_fast(a, p2)
        total = sym_N
        q_prev = 0
        q_curr = 1
        aa = p2
        bb = a
        while bb:
            q, rem = divmod(aa, bb)
            q_next = q * q_curr + q_prev
            c = q_curr % N
            total += sym_N if c == 0 else sym[(q_next * inv_table[c]) % N]
            q_prev, q_curr = q_curr, q_next
            aa, bb = bb, rem
        bins[j] += 2 * total

    # Now theta_1(T) = sum_{j=0}^{p-1} bins[j] * (1+T)^j
    # Coefficient of T^m is S_m = sum_{j=0}^{p-1} bins[j] * C(j, m)
    S0 = sum(bins)
    S1 = sum(j * bins[j] for j in range(p))
    S2 = sum((j * (j - 1) // 2) * bins[j] for j in range(p))
    S3 = sum((j * (j - 1) * (j - 2) // 6) * bins[j] for j in range(p))

    # Recall theta_1(T) = - L_p^+(T) mod (p, T^p)
    # So c_m^+ = - S_m mod p (connected period), and full period = c_m^+ / 2 mod p!
    inv2 = (p + 1) // 2
    c0_plus = (-S0)
    c1_plus_mod_p = (-S1) % p
    c2_plus_mod_p = (-S2) % p
    c3_plus_mod_p = (-S3) % p
    c2_plus_full = (c2_plus_mod_p * inv2) % p
    elapsed = time.perf_counter() - t0
    return {
        "p": p,
        "a_p": count_ap(p),
        "S0_exact": S0,
        "S1_mod_p": S1 % p,
        "c0_plus_exact": c0_plus,
        "c1_plus_mod_p": c1_plus_mod_p,
        "c2_plus_connected_mod_p": c2_plus_mod_p,
        "c2_plus_full_mod_p": c2_plus_full,
        "c3_plus_connected_mod_p": c3_plus_mod_p,
        "nonzero_mod_p": (c2_plus_mod_p != 0),
        "elapsed_sec": round(elapsed, 3),
    }


def compute_theta2_mod_p(p: int, sym: list, inv_table: list):
    """
    Compute layer-2 Mazur-Tate element theta_2(T) = sum_{a in (Z/p^3)^x} lambda(a/p^3) (1+T)^{j(a)}
    modulo (p, T^4), where theta_2(T) = + omega_2^-(T) L_p^-(T) mod omega_2(T).
    Wait: omega_2^-(T) = Phi_p(1+T) = ((1+T)^p - 1)/T = sum_{m=0}^{p-1} C(p, m+1) T^m.
    Mod p: Phi_p(1+T) = T^{p-1} (mod p), wait: NOT mod p!
    We must divide theta_2(T) by Phi_p(1+T) in Z_p[[T]] / (omega_2(T))!
    Since Phi_p(1+T) = p + C(p,2) T + C(p,3) T^2 + ... + T^{p-1} = p (1 + u_1 T + ...) + O(T^{p-1}):
    WAIT A SECOND! Look at the constant term of Phi_p(1+T): it is p!
    So theta_2(T) = Phi_p(1+T) L_p^-(T) + omega_2(T) Q(T), where:
      - theta_2(T) has coefficients divisible by p for T^0, T^1, ..., T^{p-2}?!
      YES! Because Phi_p(1+T) = p + p*(p-1)/2 * T + p*(p-1)*(p-2)/6 * T^2 + ... (mod T^{p-1}),
      and omega_2(T) = (1+T)^{p^2} - 1 = p^2 T + ... (mod T^p)!
      So dividing [T^m] theta_2(T) by p (which MUST be exact mod p^2? No, [T^m] theta_2(T) is divisible by p
      for m < p-1, and [T^m](theta_2 / Phi_p(1+T)) mod p is determined by [T^0..T^m] theta_2 mod p^2!!).
    Let's compute S_0, S_1, S_2, S_3 of theta_2(T) EXACTLY in Z (no mod p loss!) and divide by Phi_p(1+T) mod (p^2, T^4)!
    """
    t0 = time.perf_counter()
    p2 = p * p
    p3 = p2 * p
    half = p3 // 2
    bins = [0] * p2

    # Compute j(a) mod p^2 such that <a mod p^3> = (1+p)^{j(a)} mod p^3
    # Walk powers of gamma = 1 + p mod p^3 to build exact lookup table?
    # Better: <a > = a^{p-1} raised to (p-1)^{-1} mod p^2:
    # Since (1+p)^j = 1 + j*p + j(j-1)/2 * p^2 (mod p^3):
    # Build inverse map from (1 + t*p mod p^3) -> j in 0..p^2-1 by walking gamma = 1+p!
    log_1p = [0] * p2
    cur = 1
    for j in range(p2):
        # cur = 1 + t*p (mod p^3)
        t = (cur - 1) // p
        log_1p[t] = j
        cur = (cur * (1 + p)) % p3

    # For any a = r + k*p (1 <= r < p, 0 <= k < p^2):
    # Write a = omega(r) * u with u = 1 mod p!
    # Precompute omega(r) mod p^3 = r^{p^2} mod p^3 (since omega(r) = lim r^{p^k}, and r^{p^2} = omega(r) mod p^3!)
    # Check: (r^{p^2})^{p-1} = r^{p^2(p-1)} = 1 mod p^3 by Euler's theorem (phi(p^3) = p^2(p-1))!
    # And r^{p^2} = r mod p! So omega(r) = r^{p^2} mod p^3, and its inverse mod p^3 is pow(omega(r), -1, p3)!
    omega_inv = [0] * p
    for r in range(1, p):
        om = pow(r, p2, p3)
        omega_inv[r] = pow(om, -1, p3)

    sym_N = sym[N]
    for a in range(1, half + 1):
        r = a % p
        if r == 0:
            continue
        u = (a * omega_inv[r]) % p3
        j = log_1p[(u - 1) // p]
        total = sym_N
        q_prev = 0
        q_curr = 1
        aa = p3
        bb = a
        while bb:
            q, rem = divmod(aa, bb)
            q_next = q * q_curr + q_prev
            c = q_curr % N
            total += sym_N if c == 0 else sym[(q_next * inv_table[c]) % N]
            q_prev, q_curr = q_curr, q_next
            aa, bb = bb, rem
        bins[j] += 2 * total

    S0 = sum(bins)
    S1 = sum(j * bins[j] for j in range(p2))
    S2 = sum((j * (j - 1) // 2) * bins[j] for j in range(p2))
    S3 = sum((j * (j - 1) * (j - 2) // 6) * bins[j] for j in range(p2))

    # Check divisibility by p
    assert S0 == 0, f"Expected S0=0, got {S0}"
    assert S1 % p == 0 and S2 % p == 0 and S3 % p == 0, "Expected p | S_m for m=1,2,3"

    # theta_2(T) = Phi_p(1+T) * L_p^-(T) + O(omega_2(T))
    # Divide (S0 + S1 T + S2 T^2 + S3 T^3) by Phi_p(1+T) = p*(1 + a1 T + a2 T^2 + a3 T^3) + O(T^4)
    # where a_m = C(p, m+1)/p mod p!
    # Check:
    #   a_1 = (p-1)/2 = -1/2 mod p
    #   a_2 = (p-1)(p-2)/6 = 1/3 mod p
    #   a_3 = (p-1)(p-2)(p-3)/24 = -1/4 mod p
    # So (theta_2 / p) mod (p, T^4) = (1 + a1 T + a2 T^2 + a3 T^3) * (c0 + c1 T + c2 T^2 + c3 T^3) mod (p, T^4)!
    t_coeffs = [0, (S1 // p) % p, (S2 // p) % p, (S3 // p) % p]
    a1 = ((p - 1) // 2) % p
    a2 = ((p - 1) * (p - 2) // 6) % p
    a3 = ((p - 1) * (p - 2) * (p - 3) // 24) % p
    c0 = t_coeffs[0]
    c1 = (t_coeffs[1] - a1 * c0) % p
    c2 = (t_coeffs[2] - a1 * c1 - a2 * c0) % p
    c3 = (t_coeffs[3] - a1 * c2 - a2 * c1 - a3 * c0) % p
    inv2 = (p + 1) // 2
    elapsed = time.perf_counter() - t0
    return {
        "p": p,
        "S0_exact": S0,
        "S1_div_p_mod_p": t_coeffs[1],
        "c1_minus_mod_p": c1,
        "c2_minus_connected_mod_p": c2,
        "c2_minus_full_mod_p": (c2 * inv2) % p,
        "c3_minus_connected_mod_p": c3,
        "elapsed_sec": round(elapsed, 3),
    }


def main():
    sym = compute_389a1_symbol()
    inv_table = [0] + [pow(c, N - 2, N) for c in range(1, N)]

    # Verify fast evaluator equals exact evaluator on 500 rationals
    for a in range(1, 500):
        assert cf_eval_symbol(a, 107 * 107, sym) == cf_eval_fast(a, 107 * 107, sym, inv_table)
    print("Verified fast continued-fraction evaluator against exact evaluator on 499/499 test cusps.")

    results = {
        "curve": "389a1",
        "model": [0, 1, 1, -2, 0],
        "conductor": 389,
        "sturm_bound_checked": 67,
        "theta1_results": [],
        "theta2_p107": None,
    }

    # Audit p = 107 (theta_1 and theta_2), then explore all supersingular primes <= 3000: 599, 1049, 2957!
    for p in [107, 599, 1049, 2957]:
        ap = count_ap(p)
        assert ap == 0, f"Expected a_{p} = 0, got {ap}"
        res = compute_theta1_mod_p(p, sym, inv_table)
        results["theta1_results"].append(res)
        print(f"theta_1 at p={p}: a_p={res['a_p']}, S0={res['S0_exact']}, c1+ mod p={res['c1_plus_mod_p']}, "
              f"c2+ (conn) mod p={res['c2_plus_connected_mod_p']}, c2+ (full) mod p={res['c2_plus_full_mod_p']}, "
              f"c3+ (conn) mod p={res['c3_plus_connected_mod_p']} [{res['elapsed_sec']}s]")

    res2 = compute_theta2_mod_p(107, sym, inv_table)
    results["theta2_p107"] = res2
    print(f"theta_2 at p=107: S0={res2['S0_exact']}, c1- mod 107={res2['c1_minus_mod_p']}, "
          f"c2- (conn) mod 107={res2['c2_minus_connected_mod_p']}, c2- (full) mod 107={res2['c2_minus_full_mod_p']}, "
          f"c3- (conn) mod 107={res2['c3_minus_connected_mod_p']} [{res2['elapsed_sec']}s]")

    out_path = Path(__file__).resolve().parent / "theta1_receipt.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote receipt to {out_path}")


if __name__ == "__main__":
    main()
