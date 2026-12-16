"""
Clean-room exact definite quaternion algebra B_389 = (-2, -389 / Q) Brandt module,
Gross point L-values, and Bertolini-Darmon / Castella-Hsieh anticyclotomic theta element engine.

Maximal order R multiplication table from PARI/GP alginit(nfinit(y), [-2, -389]),
independently verified for associativity and det(Gram) = 389^2.
"""
import time
import math
import json
from fractions import Fraction
import numpy as np

# ---------------------------------------------------------------------------
# 1. Exact multiplication table of maximal order R in B_389 = (-2, -389 / Q)
# ---------------------------------------------------------------------------
MULT = [
    [(1, 0, 0, 0),  (0, 1, 0, 0),   (0, 0, 1, 0),   (0, 0, 0, 1)],
    [(0, 1, 0, 0),  (-2, 0, 0, 0),  (0, 1, 0, -2),  (-1, 0, 1, 0)],
    [(0, 0, 1, 0),  (-2, 0, 0, 2),  (-98, 0, 1, 0), (-1, -49, 1, 1)],
    [(0, 0, 0, 1),  (0, 1, -1, 0),  (0, 49, 0, 0),  (-49, 0, 0, 1)],
]

TRD_BASIS = [2, 0, 1, 1]
CONJ_BASIS = [
    (1, 0, 0, 0),
    (0, -1, 0, 0),
    (1, 0, -1, 0),
    (1, 0, 0, -1),
]

def rmul(x, y):
    r0 = r1 = r2 = r3 = 0
    for u in range(4):
        xu = x[u]
        if xu == 0:
            continue
        mu = MULT[u]
        for v in range(4):
            yv = y[v]
            if yv == 0:
                continue
            p = xu * yv
            t = mu[v]
            r0 += p * t[0]
            r1 += p * t[1]
            r2 += p * t[2]
            r3 += p * t[3]
    return (r0, r1, r2, r3)

def rconj(x):
    return (
        x[0] + x[2] + x[3],
        -x[1],
        -x[2],
        -x[3],
    )

def rtrd(x):
    return 2*x[0] + x[2] + x[3]

# Check associativity on all 64 basis triples
for _a in range(4):
    _ea = tuple(1 if _t == _a else 0 for _t in range(4))
    for _b in range(4):
        _eb = tuple(1 if _t == _b else 0 for _t in range(4))
        for _c in range(4):
            _ec = tuple(1 if _t == _c else 0 for _t in range(4))
            assert rmul(rmul(_ea, _eb), _ec) == rmul(_ea, rmul(_eb, _ec))

GRAM_R = [[0]*4 for _ in range(4)]
for _u in range(4):
    _eu = tuple(1 if _t == _u else 0 for _t in range(4))
    for _v in range(4):
        _ev = tuple(1 if _t == _v else 0 for _t in range(4))
        GRAM_R[_u][_v] = rtrd(rmul(_eu, rconj(_ev)))

GRAM_R_NP = np.array(GRAM_R, dtype=np.float64)
assert round(np.linalg.det(GRAM_R_NP)) == 389 * 389

def rnrd(x):
    s = 0
    for u in range(4):
        xu = x[u]
        if xu:
            gu = GRAM_R[u]
            for v in range(4):
                if x[v]:
                    s += xu * x[v] * gu[v]
    return s // 2

# ---------------------------------------------------------------------------
# 2. Fast exact Z-lattice HNF, float-assisted exact LLL, and Fincke-Pohst
# ---------------------------------------------------------------------------
def hnf_rows(rows):
    A = [list(map(int, r)) for r in rows]
    m = len(A)
    piv_row = 0
    for col in range(4):
        while True:
            nz = [r for r in range(piv_row, m) if A[r][col] != 0]
            if not nz:
                break
            best = min(nz, key=lambda r: abs(A[r][col]))
            A[piv_row], A[best] = A[best], A[piv_row]
            if A[piv_row][col] < 0:
                A[piv_row] = [-v for v in A[piv_row]]
            piv = A[piv_row][col]
            changed = False
            for r in range(piv_row + 1, m):
                if A[r][col] != 0:
                    q = A[r][col] // piv
                    for c in range(col, 4):
                        A[r][c] -= q * A[piv_row][c]
                    if A[r][col] != 0:
                        changed = True
            if not changed:
                break
        if piv_row < m and A[piv_row][col] != 0:
            piv = A[piv_row][col]
            for r in range(piv_row):
                q = A[r][col] // piv
                if q != 0:
                    for c in range(col, 4):
                        A[r][c] -= q * A[piv_row][c]
            piv_row += 1
    assert piv_row == 4
    return tuple(tuple(A[r]) for r in range(4))

def ideal_norm(H):
    idx = H[0][0] * H[1][1] * H[2][2] * H[3][3]
    n = math.isqrt(idx)
    assert n * n == idx
    return n

def mat_gram_rows(B):
    G = [[0]*4 for _ in range(4)]
    for i in range(4):
        bi = B[i]
        for j in range(i, 4):
            bj = B[j]
            s = 0
            for u in range(4):
                if bi[u]:
                    gu = GRAM_R[u]
                    for v in range(4):
                        if bj[v]:
                            s += bi[u] * bj[v] * gu[v]
            G[i][j] = G[j][i] = s
    return G

def lll_reduce_rows(B_rows):
    """Fast unimodular LLL on 4 rows in R-coords using float GS with exact integer updates."""
    B = [list(r) for r in B_rows]
    def gs_float(B):
        Bf = np.array(B, dtype=np.float64)
        # Inner product in GRAM_R_NP
        Bstar = Bf.copy()
        mu = np.zeros((4, 4), dtype=np.float64)
        norm2 = np.zeros(4, dtype=np.float64)
        for i in range(4):
            for j in range(i):
                mu[i, j] = float(Bf[i] @ GRAM_R_NP @ Bstar[j]) / norm2[j]
                Bstar[i] -= mu[i, j] * Bstar[j]
            norm2[i] = float(Bstar[i] @ GRAM_R_NP @ Bstar[i])
        return mu, norm2

    mu, norm2 = gs_float(B)
    k = 1
    steps = 0
    while k < 4 and steps < 200:
        steps += 1
        for j in range(k - 1, -1, -1):
            if abs(mu[k, j]) > 0.5001:
                q = int(round(mu[k, j]))
                if q != 0:
                    for c in range(4):
                        B[k][c] -= q * B[j][c]
                    mu, norm2 = gs_float(B)
        if norm2[k] >= (0.75 - mu[k, k-1]**2) * norm2[k-1]:
            k += 1
        else:
            B[k], B[k-1] = B[k-1], B[k]
            mu, norm2 = gs_float(B)
            k = max(k - 1, 1)
    return [tuple(r) for r in B]

def short_vectors(B_rows, max_norm2):
    """Exact Fincke-Pohst enumeration of all nonzero v in Z^4*B_rows with 2*nrd(v) <= max_norm2."""
    B = lll_reduce_rows(B_rows)
    G = mat_gram_rows(B)
    Gf = np.array(G, dtype=np.float64)
    L = np.linalg.cholesky(Gf)
    U = L.T
    bound = float(max_norm2) * (1.0 + 1e-7) + 1e-5
    results = []

    def rec(k, c, partial_norm2):
        rem = bound - partial_norm2
        if rem < 0.0:
            return
        shift = 0.0
        for j in range(k + 1, 4):
            shift += U[k, j] * c[j]
        radius = math.sqrt(rem) / U[k, k]
        center = -shift / U[k, k]
        lo = math.ceil(center - radius - 1e-6)
        hi = math.floor(center + radius + 1e-6)
        for ck in range(lo, hi + 1):
            c[k] = ck
            val = U[k, k] * ck + shift
            pn = partial_norm2 + val * val
            if pn <= bound:
                if k == 0:
                    if c[0] or c[1] or c[2] or c[3]:
                        v = (
                            c[0]*B[0][0] + c[1]*B[1][0] + c[2]*B[2][0] + c[3]*B[3][0],
                            c[0]*B[0][1] + c[1]*B[1][1] + c[2]*B[2][1] + c[3]*B[3][1],
                            c[0]*B[0][2] + c[1]*B[1][2] + c[2]*B[2][2] + c[3]*B[3][2],
                            c[0]*B[0][3] + c[1]*B[1][3] + c[2]*B[2][3] + c[3]*B[3][3],
                        )
                        n2 = 2 * rnrd(v)
                        if n2 <= max_norm2:
                            results.append((n2, v))
                else:
                    rec(k - 1, c, pn)

    rec(3, [0, 0, 0, 0], 0.0)
    return results

def ideal_prod(I_rows, J_rows):
    return hnf_rows([rmul(x, y) for x in I_rows for y in J_rows])

def ideal_conj(I_rows):
    return hnf_rows([rconj(x) for x in I_rows])

def ideal_colon_left(I_rows, J_rows):
    return ideal_prod(I_rows, ideal_conj(J_rows))

def theta_fingerprint(I_rows, nI, max_k=4):
    """Theta series counts of (1/nI)*nrd on I (invariant of right ideal class!)."""
    sv = short_vectors(I_rows, 2 * max_k * nI)
    counts = [0] * (max_k + 1)
    for n2, _ in sv:
        assert n2 % (2 * nI) == 0
        k = n2 // (2 * nI)
        if k <= max_k:
            counts[k] += 1
    return tuple(counts)

def are_right_equiv(I_rows, nI, J_rows, nJ):
    L = ideal_colon_left(J_rows, I_rows)
    target2 = 2 * nI * nJ
    sv = short_vectors(L, target2)
    return any(n2 == target2 for n2, _ in sv)

def unit_half_order(I_rows, nI):
    L = ideal_colon_left(I_rows, I_rows)
    target2 = 2 * nI * nI
    sv = short_vectors(L, target2)
    cnt = sum(1 for n2, _ in sv if n2 == target2)
    assert cnt % 2 == 0 and cnt >= 2
    return cnt // 2

def subideals_of_norm(I_rows, nI, ell):
    P = ideal_colon_left(I_rows, I_rows)
    found = set()
    for c0 in range(ell):
        for c1 in range(ell):
            for c2 in range(ell):
                for c3 in range(ell):
                    if not (c0 or c1 or c2 or c3):
                        continue
                    v = (
                        c0*P[0][0] + c1*P[1][0] + c2*P[2][0] + c3*P[3][0],
                        c0*P[0][1] + c1*P[1][1] + c2*P[2][1] + c3*P[3][1],
                        c0*P[0][2] + c1*P[1][2] + c2*P[2][2] + c3*P[3][2],
                        c0*P[0][3] + c1*P[1][3] + c2*P[2][3] + c3*P[3][3],
                    )
                    nv = rnrd(v)
                    if (nv // (nI * nI)) % ell != 0:
                        continue
                    gens = []
                    for x in I_rows:
                        vx = rmul(v, x)
                        gens.append(tuple(t // nI for t in vx))
                        gens.append(tuple(ell * t for t in x))
                    J = hnf_rows(gens)
                    if ideal_norm(J) == ell * nI:
                        found.add(J)
                        if len(found) == ell + 1:
                            return list(found)
    raise RuntimeError(f"Found only {len(found)} subideals of norm {ell}")

def reduce_ideal(I_rows):
    nI = ideal_norm(I_rows)
    cI = ideal_conj(I_rows)
    B = lll_reduce_rows(cI)
    best_v = min(B, key=lambda v: rnrd(v))
    sv = short_vectors(cI, 2 * rnrd(best_v))
    _, v0 = min(sv, key=lambda t: t[0])
    gens = [tuple(t // nI for t in rmul(v0, x)) for x in I_rows]
    return hnf_rows(gens)

# ---------------------------------------------------------------------------
# 3. Build Cl(R) and 389a1 eigenfunction phi_f
# ---------------------------------------------------------------------------
class Brandt389:
    def __init__(self):
        t0 = time.time()
        R0 = ((1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1))
        self.classes = [R0]
        self.norms = [1]
        self.ws = [unit_half_order(R0, 1)]
        self.fps = [theta_fingerprint(R0, 1)]
        self.fp_buckets = {self.fps[0]: [0]}
        mass = Fraction(1, self.ws[0])
        target_mass = Fraction(389 - 1, 12)

        queue = [0]
        while mass < target_mass and queue:
            idx = queue.pop(0)
            for J in subideals_of_norm(self.classes[idx], self.norms[idx], 2):
                Jr = reduce_ideal(J)
                nJr = ideal_norm(Jr)
                fp = theta_fingerprint(Jr, nJr)
                matched = False
                for k in self.fp_buckets.get(fp, []):
                    if are_right_equiv(self.classes[k], self.norms[k], Jr, nJr):
                        matched = True
                        break
                if not matched:
                    w_new = unit_half_order(Jr, nJr)
                    new_id = len(self.classes)
                    self.classes.append(Jr)
                    self.norms.append(nJr)
                    self.ws.append(w_new)
                    self.fps.append(fp)
                    self.fp_buckets.setdefault(fp, []).append(new_id)
                    mass += Fraction(1, w_new)
                    queue.append(new_id)
                    if mass >= target_mass:
                        break
        assert mass == target_mass
        self.h = len(self.classes)
        # Precompute left orders P_i = n_i * R_L(I_i)
        self.left_P = [ideal_colon_left(self.classes[i], self.classes[i]) for i in range(self.h)]
        print(f"[Brandt389] h={self.h}, mass={mass}, built in {time.time()-t0:.2f}s (buckets={len(self.fp_buckets)})")

        # Compute Brandt matrices and phi_f
        t1 = time.time()
        self.B2 = self.brandt_matrix(2)
        self.B3 = self.brandt_matrix(3)
        self.B5 = self.brandt_matrix(5)
        self.B7 = self.brandt_matrix(7)
        self.B11 = self.brandt_matrix(11)
        self.B13 = self.brandt_matrix(13)
        a_389 = {2: -2, 3: -2, 5: -3, 7: -5, 11: -4, 13: -3}
        self.phi = self._find_eigenvec(a_389)
        phi_np = np.array(self.phi, dtype=np.int64)
        for ell, B in [(2,self.B2), (3,self.B3), (5,self.B5), (7,self.B7), (11,self.B11), (13,self.B13)]:
            assert np.array_equal(B @ phi_np, a_389[ell] * phi_np), f"B_{ell} mismatch!"
        assert sum(Fraction(self.phi[i], self.ws[i]) for i in range(self.h)) == 0
        self.pet = sum(Fraction(self.phi[i]**2, self.ws[i]) for i in range(self.h))
        print(f"[Brandt389] Verified B_2..B_13 eigenfunction phi_f in {time.time()-t1:.2f}s! <phi,phi>_B = {self.pet}")

    def class_index(self, I_rows):
        Jr = reduce_ideal(I_rows)
        nJr = ideal_norm(Jr)
        fp = theta_fingerprint(Jr, nJr)
        for k in self.fp_buckets.get(fp, []):
            if are_right_equiv(self.classes[k], self.norms[k], Jr, nJr):
                return k
        raise RuntimeError("Ideal not found in Cl(R)!")

    def brandt_matrix(self, ell):
        h = self.h
        M = [[0]*h for _ in range(h)]
        for i in range(h):
            for j in range(h):
                L = ideal_colon_left(self.classes[i], self.classes[j])
                target2 = 2 * ell * self.norms[i] * self.norms[j]
                sv = short_vectors(L, target2)
                cnt = sum(1 for n2, _ in sv if n2 == target2)
                assert cnt % (2 * self.ws[j]) == 0
                M[i][j] = cnt // (2 * self.ws[j])
            assert sum(M[i]) == ell + 1
        return np.array(M, dtype=np.int64)

    def _find_eigenvec(self, a_map):
        h = self.h
        rows = []
        for ell, B in [(2, self.B2), (3, self.B3)]:
            M = B - a_map[ell] * np.eye(h, dtype=np.int64)
            for r in M:
                rows.append([Fraction(int(v)) for v in r])
        m = len(rows)
        piv_cols = []
        r = 0
        for c in range(h):
            piv = next((i for i in range(r, m) if rows[i][c] != 0), None)
            if piv is None:
                continue
            rows[r], rows[piv] = rows[piv], rows[r]
            pv = rows[r][c]
            rows[r] = [v / pv for v in rows[r]]
            for i in range(m):
                if i != r and rows[i][c] != 0:
                    f = rows[i][c]
                    rows[i] = [rows[i][j] - f * rows[r][j] for j in range(h)]
            piv_cols.append(c)
            r += 1
        free_cols = [c for c in range(h) if c not in piv_cols]
        assert len(free_cols) == 1
        fc = free_cols[0]
        vec = [Fraction(0)] * h
        vec[fc] = Fraction(1)
        for idx, pc in enumerate(piv_cols):
            vec[pc] = -rows[idx][fc]
        lcm_den = 1
        for x in vec:
            lcm_den = math.lcm(lcm_den, x.denominator)
        phi = [int(x * lcm_den) for x in vec]
        g = 0
        for x in phi:
            g = math.gcd(g, abs(x))
        phi = [x // g for x in phi]
        for x in phi:
            if x != 0:
                if x < 0:
                    phi = [-t for t in phi]
                break
        return phi

    # -----------------------------------------------------------------------
    # 4. Optimal embeddings of O_K into R_L(I_i) and Gross point orbit
    # -----------------------------------------------------------------------
    def find_optimal_embedding(self, D):
        """
        Find an optimal embedding of O_K (disc D < 0 fundamental, 389 inert in K)
        into R_L(I_i) for some class i.
        O_K = Z[omega], omega^2 - b*omega + c = 0 where b = D % 2, c = (b^2 - D)//4.
        In P_i = n_i * R_L(I_i), an embedding element gamma = v / n_i satisfies:
          trd(v) = b * n_i,  nrd(v) = c * n_i^2.
        Returns (i, v) where v in P_i represents n_i * gamma.
        """
        b = D % 2
        c = (b*b - D) // 4
        for i in range(self.h):
            nI = self.norms[i]
            P = self.left_P[i]
            target2 = 2 * c * nI * nI
            sv = short_vectors(P, target2)
            for n2, v in sv:
                if n2 == target2 and rtrd(v) == b * nI:
                    return i, v
        raise RuntimeError(f"No optimal embedding found for D={D}")

    def split_matrix_embedding(self, class_idx, v_emb, D, q, prec_mod):
        """
        Construct an explicit isomorphism iota_q : R_L(I_i) / q^prec R_L(I_i) -> M_2(Z / q^prec Z)
        sending gamma = v_emb / n_i (the generator omega of O_K) to diag(lam1, lam2) mod q^prec!
        Note: q must be odd, q != 389, q split in K (so (D/q) = +1), and we work directly on
        the 4-dim Z/q^prec Z-algebra R_L(I_i) represented by basis B_i = (1/n_i) * P_i.
        """
        M = q ** prec_mod
        nI = self.norms[class_idx]
        P = self.left_P[class_idx]
        assert math.gcd(nI, q) == 1 or True  # handle q | nI cleanly by dividing exact integer products!
        # Wait: even if q | nI, we can compute the EXACT integer multiplication table of R_L(I_i)
        # on the basis rows of P (representing b_u = P[u] / nI)!
        # Let's express P[u] * P[v] / nI as an exact integer linear combination of P[0..3]!
        P_mat = np.array(P, dtype=np.int64)  # rows are P[0..3]
        # Solve x * P_mat = prod over Fractions (tiny 4x4, done once!)
        P_inv = self._inv4_frac(P)
        def to_order_coords(w_in_P):
            # w_in_P is a 4-tuple in R lying in P; express as int coords in P-basis
            res = []
            for j in range(4):
                s = sum(Fraction(w_in_P[k]) * P_inv[k][j] for k in range(4))
                assert s.denominator == 1
                res.append(s.numerator)
            return tuple(res)

        # Order mult table OMULT[u][v] = coords of (P[u]/nI)*(P[v]/nI) in P/nI basis
        OMULT = [[None]*4 for _ in range(4)]
        for u in range(4):
            for v in range(4):
                prod = rmul(P[u], P[v])
                assert all(t % nI == 0 for t in prod)
                prod_nI = tuple(t // nI for t in prod)
                OMULT[u][v] = to_order_coords(prod_nI)

        def omul_mod(x, y, mod):
            r0 = r1 = r2 = r3 = 0
            for u in range(4):
                xu = x[u] % mod
                if xu == 0:
                    continue
                mu = OMULT[u]
                for v in range(4):
                    yv = y[v] % mod
                    if yv == 0:
                        continue
                    p = (xu * yv) % mod
                    t = mu[v]
                    r0 += p * t[0]; r1 += p * t[1]; r2 += p * t[2]; r3 += p * t[3]
            return (r0 % mod, r1 % mod, r2 % mod, r3 % mod)

        # Coords of 1 (which is nI * e_0 in P) and gamma (which is v_emb in P)
        one_c = to_order_coords((nI, 0, 0, 0))
        gam_c = to_order_coords(v_emb)

        # Solve x^2 - b*x + c = 0 mod q^prec_mod via Hensel lifting
        b = D % 2
        c = (b*b - D) // 4
        # Root mod q
        r0 = None
        for t in range(q):
            if (t*t - b*t + c) % q == 0:
                r0 = t
                break
        assert r0 is not None and (2*r0 - b) % q != 0
        lam1 = r0
        cur = q
        while cur < M:
            nxt = min(cur * cur, M)
            fval = (lam1*lam1 - b*lam1 + c) % nxt
            deriv = (2*lam1 - b) % nxt
            lam1 = (lam1 - fval * pow(deriv, -1, nxt)) % nxt
            cur = nxt
        lam2 = (b - lam1) % M
        assert (lam1 * lam2 - c) % M == 0
        inv_diff = pow((lam1 - lam2) % M, -1, M)

        # Primitive orthogonal idempotents in R_L(I_i) / M:
        # e11 = (gamma - lam2 * 1) / (lam1 - lam2) -> diag(1, 0)
        # e22 = 1 - e11                            -> diag(0, 1)
        e11 = tuple(((gam_c[k] - lam2 * one_c[k]) * inv_diff) % M for k in range(4))
        e22 = tuple((one_c[k] - e11[k]) % M for k in range(4))
        assert omul_mod(e11, e11, M) == e11
        assert omul_mod(e22, e22, M) == e22
        assert omul_mod(e11, e22, M) == (0, 0, 0, 0)

        # Find e12 in e11 * O * e22 that is nonzero mod q, and e21 in e22 * O * e11
        # such that e12 * e21 = e11 (mod M)!
        e12 = None
        for u in range(4):
            eu = tuple(1 if k == u else 0 for k in range(4))
            cand = omul_mod(omul_mod(e11, eu, M), e22, M)
            if any(x % q != 0 for x in cand):
                e12 = cand
                break
        assert e12 is not None
        e21_raw = None
        for u in range(4):
            eu = tuple(1 if k == u else 0 for k in range(4))
            cand = omul_mod(omul_mod(e22, eu, M), e11, M)
            prod = omul_mod(e12, cand, M)
            # prod is a scalar multiple s * e11 mod M
            # find entry where e11[k] is unit mod q
            k0 = next(k for k in range(4) if e11[k] % q != 0)
            s = (prod[k0] * pow(e11[k0], -1, M)) % M
            if s % q != 0:
                inv_s = pow(s, -1, M)
                e21_raw = tuple((cand[k] * inv_s) % M for k in range(4))
                break
        assert e21_raw is not None
        e21 = e21_raw
        assert omul_mod(e12, e21, M) == e11
        assert omul_mod(e21, e12, M) == e22
        assert omul_mod(e12, e12, M) == (0, 0, 0, 0)
        assert omul_mod(e21, e21, M) == (0, 0, 0, 0)
        # Verify gamma = lam1*e11 + lam2*e22 mod M!
        gam_chk = tuple((lam1*e11[k] + lam2*e22[k]) % M for k in range(4))
        assert gam_chk == tuple(x % M for x in gam_c)

        # Return matrix units (e11, e12, e21, e22) as elements of P = nI * R_L(I_i) mod M!
        def order_to_P(coords):
            return tuple(
                sum(coords[u] * P[u][k] for u in range(4))
                for k in range(4)
            )
        return (order_to_P(e11), order_to_P(e12), order_to_P(e21), order_to_P(e22), lam1, lam2)

    def _inv4_frac(self, M4):
        A = [[Fraction(M4[i][j]) for j in range(4)] + [Fraction(1 if i == j else 0) for j in range(4)] for i in range(4)]
        for i in range(4):
            piv = next(r for r in range(i, 4) if A[r][i] != 0)
            A[i], A[piv] = A[piv], A[i]
            pv = A[i][i]
            A[i] = [v / pv for v in A[i]]
            for r in range(4):
                if r != i and A[r][i] != 0:
                    f = A[r][i]
                    A[r] = [A[r][c] - f * A[i][c] for c in range(8)]
        return [row[4:] for row in A]

    def gross_point_class(self, base_idx, mat_units, q, k, a):
        """
        Compute the ideal class of P_k^a = (r_k(a) * hat{R_i}) cap B * I_i,
        where r_k(a) = iota_q^{-1}((1, a*q^{-k}; 0, 1)) => q^k * r_k(a) = (q^k, a; 0, q^k).
        Note: for k = 0, r_0(a) in GL_2(Z_q), so P_0^a = I_i (base_idx)!
        For k >= 1: take beta_P in P_i representing n_i * (q^k * e11 + a * e12 + q^k * e22) mod q^{2k},
        Wait: (beta_P / n_i) * I_i + q^{2k} * I_i has norm q^{2k} * n_i?
        CHECK: (q^k, a; 0, q^k) has det = q^{2k}, SNF = diag(1, q^{2k}), so the right ideal
        (q^k, a; 0, q^k) * M_2(Z_q) contains q^{2k} M_2(Z_q) and has index q^{4k} (reduced norm q^{2k})!
        Wait: check whether r_k(a) has left-ideal vs right-ideal convention in Castella-Hsieh!
        CH line 1976: P_k^a := (r_k(a) * hat{R}) cap B (a RIGHT R-ideal!).
        And if we scale by q^k, q^k * r_k(a) * hat{R} = (q^k, a; 0, q^k) * hat{R} is an integral RIGHT R-ideal
        in the EXACT same right ideal class as P_k^a (since q^k is a rational scalar in Q^\times)!
        Wait: careful! In CH line 1976, P_k^a = (r_k(a) * hat{R}) cap B is a right R-ideal of R_i (or R),
        so we multiply on the LEFT of I_i: (beta_P / n_i) * I_i + q^{2k} * I_i!
        Let's verify: its reduced norm MUST be q^{2k} * n_i!
        """
        if k == 0:
            return base_idx
        qk = q ** k
        q2k = qk * qk
        e11, e12, e21, e22, _, _ = mat_units
        nI = self.norms[base_idx]
        I_rows = self.classes[base_idx]
        a_mod = a % q2k
        # beta_P = qk * e11 + a * e12 + qk * e22 (in P_i, representing nI * beta)
        beta_P = tuple((qk * e11[j] + a_mod * e12[j] + qk * e22[j]) for j in range(4))
        # Build J = (beta_P / nI) * I_i + q^{2k} * I_i
        gens = []
        for x in I_rows:
            bx = rmul(beta_P, x)
            assert all(t % nI == 0 for t in bx)
            gens.append(tuple(t // nI for t in bx))
            gens.append(tuple(q2k * t for t in x))
        J = hnf_rows(gens)
        assert ideal_norm(J) == q2k * nI, f"Norm mismatch: {ideal_norm(J)} vs {q2k * nI}"
        return self.class_index(J)

    def compute_theta_h1(self, D, q, n_layer, a_q_curve):
        """
        Compute Castella-Hsieh Appendix §6 theta element Theta_{f/K, n}(T) mod (q^{n+1}, T^q)
        for class number 1 field K = Q(sqrt(D)).
        """
        t0 = time.time()
        base_idx, v_emb = self.find_optimal_embedding(D)
        # Need precision mod q^{2*(n_layer+1)}
        prec = 2 * (n_layer + 1)
        mat_units = self.split_matrix_embedding(base_idx, v_emb, D, q, prec)

        # Compute alpha_q = unit root of x^2 - a_q*x + q = 0 mod q^{n_layer + 2}
        mod_a = q ** (n_layer + 2)
        alpha = a_q_curve % q
        cur = q
        while cur < mod_a:
            nxt = min(cur * cur, mod_a)
            fv = (alpha*alpha - a_q_curve*alpha + q) % nxt
            dv = (2*alpha - a_q_curve) % nxt
            alpha = (alpha - fv * pow(dv, -1, nxt)) % nxt
            cur = nxt
        assert (alpha*alpha - a_q_curve*alpha + q) % mod_a == 0

        # Teichmuller lifts mu_{q-1} mod q^{2*(n_layer+1)}
        M = q ** prec
        teich = []
        for r in range(1, q):
            z = r
            # z -> z^q repeated lifts to Teichmuller representative
            for _ in range(prec + 2):
                z = pow(z, q, M)
            assert pow(z, q - 1, M) == 1
            teich.append(z)
        # Note: u_K = #O_K^\times / 2; for D = -8, u_K = 1, and -1 is in mu_{q-1},
        # CH sums over ALL a in mu_{q-1}.

        u = 1 + q
        qn = q ** n_layer
        # Compute c_i = sum_{a in mu_{q-1}} (alpha * phi(P_n^{a u^i}) - phi(P_{n+1}^{a u^i})) mod q^{n_layer+1}
        # Note: by norm compatibility, we can compute P_n^{a u^i} and P_{n+1}^{a u^i}!
        # Wait: P_k^{-a} has the same class as P_k^a? Let's check!
        # Wait: (-1, 0; 0, 1) * (1, a*q^{-k}; 0, 1) = (-1, -a*q^{-k}; 0, 1) = (1, a*q^{-k}; 0, 1) * (-1, 0; 0, 1),
        # so P_k^{-a} is conjugate by (-1,0;0,1) which is NOT in K^\times unless -1 in K^\times! Wait: -1 IS in O_K^\times
        # and maps to (-1, 0; 0, -1), which commutes! So (-a) gives (1, -a*q^{-k}; 0, 1) which is conjugated by diag(-1, 1) in R_q^\times!
        # Let's NOT assume symmetry — compute ALL (q-1)*q^n directly (for q=11, n=2: 10*121 = 1210 points — wait:
        # check if a -> -a gives identical ideal class: diag(-1,1) is in GL_2(Z_q) = R_q^\times, NOT global B^\times, so don't assume!).
        mod_res = q ** (n_layer + 1)
        inv_alpha_pow = pow(alpha, -(n_layer + 1), mod_res)

        coeffs_u = [0] * qn
        ui = 1
        for i in range(qn):
            s = 0
            for a in teich:
                au = (a * ui) % M
                id_n = self.gross_point_class(base_idx, mat_units, q, n_layer, au)
                id_n1 = self.gross_point_class(base_idx, mat_units, q, n_layer + 1, au)
                s += alpha * self.phi[id_n] - self.phi[id_n1]
            coeffs_u[i] = (s * inv_alpha_pow) % mod_res
            ui = (ui * u) % M

        # Expand sum_{i=0}^{q^n - 1} coeffs_u[i] * (1 + T)^i mod (mod_res, T^q)
        # Coefficient of T^j is sum_{i=j}^{q^n - 1} coeffs_u[i] * binom(i, j) mod mod_res
        theta_T = [0] * q
        for j in range(q):
            tot = 0
            for i in range(j, qn):
                tot = (tot + coeffs_u[i] * math.comb(i, j)) % mod_res
            theta_T[j] = tot
        print(f"[Theta h=1] D={D}, q={q}, n={n_layer} done in {time.time()-t0:.2f}s")
        print(f"  Theta mod (q^{n_layer+1}, T^{q}) = {theta_T}")
        print(f"  Theta mod (q^{n_layer},   T^{q}) = {[c % (q**n_layer) for c in theta_T]}")
        return theta_T


if __name__ == "__main__":
    B = Brandt389()
    # Calibrate on Castella-Hsieh Table 1: 389a1, q=11, D=-8 (-d=-2), n=2!
    # Expected from CH Table 1 (p. 27):
    #   [0, 0, 10, 69, 1, 103, 106, 66, 11, 55, 110] mod 121 (up to overall sign +-1 and (1+T)^k shift / T -> (1+T)^-1 - 1!)
    th = B.compute_theta_h1(D=-8, q=11, n_layer=2, a_q_curve=-4)
    ch_pub = [0, 0, 10, 69, 1, 103, 106, 66, 11, 55, 110]
    mod2 = 121
    th2 = [c % mod2 for c in th]
    print("  CH Table 1 published (mod 121):", ch_pub)
    # Check ratio mod 121 against ch_pub (and its negative, and T -> (1+T)^-1 - 1)
    if th2[2] % 11 != 0:
        ratio = (ch_pub[2] * pow(th2[2], -1, mod2)) % mod2
        scaled = [(c * ratio) % mod2 for c in th2]
        print(f"  th2 * {ratio} mod 121:          {scaled}")
        print(f"  EXACT MATCH with CH Table 1?    {scaled == ch_pub}")
