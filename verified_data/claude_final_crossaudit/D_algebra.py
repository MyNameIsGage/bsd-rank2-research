"""Claude audit D: exact algebra behind the weighted-determinant and Cassels-Tate derivations (own code, stdlib only).
1. Cauchy-Binet: [prod X_i] det(sum_i X_i b_i v_i^T v_i) = det(U)^2 prod b_i            (determinant.md, statement)
2. Complementary minors: for B a basis of ker(A^T), det B_J = c * eps(I,J) * det A_I, c independent of I
                                                                                          (determinant.md, 'complementary minor')
3. Vertical coefficient: [T^r] det M(T) = det H_f * q^L * prod det U_j                     (frontier_cassels_tate_sign step 3)
4. Arithmetic of the Cassels-Tate table, the vertical t^2 table, the 1058c1 determinants and the Kolyvagin densities."""
import itertools, random, json, math
from fractions import Fraction as Fr

def det(M):
    M = [[Fr(x) for x in r] for r in M]; n = len(M); d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None: return Fr(0)
        if p != c: M[c], M[p] = M[p], M[c]; d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return d

def perm_sign(seq):
    s = 1; seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
    return s

rng = random.Random(20261201); out = {}

# 1. Cauchy-Binet coefficient (exact over Q; implies the F_p statement)
ok = 0; T1 = 300
for _ in range(T1):
    k = rng.randint(1, 5)
    V = [[rng.randint(-6, 6) for _ in range(k)] for _ in range(k)]; b = [rng.randint(-5, 5) for _ in range(k)]
    A = [[[b[i] * V[i][r] * V[i][c] for c in range(k)] for r in range(k)] for i in range(k)]
    coef = Fr(0)   # finite difference: coefficient of X_1...X_k (each X_i has degree <= 1 since A_i has rank <= 1)
    for S in itertools.product([0, 1], repeat=k):
        Msum = [[sum(A[i][r][c] for i in range(k) if S[i]) for c in range(k)] for r in range(k)]
        coef += (-1) ** (k - sum(S)) * det(Msum)
    ok += coef == det(V) ** 2 * math.prod(b)
out['cauchy_binet'] = f'{ok}/{T1}'

# 2. complementary minors of ker(A^T) over F_p (p=5,7,13)
def nullspace_mod(A, p):   # columns spanning {x : x^T A = 0}, i.e. ker(A^T), A is m x k
    m, k = len(A), len(A[0]); M = [[A[r][c] % p for r in range(m)] for c in range(k)]  # A^T, k x m
    piv = []; r = 0
    for c in range(m):
        pr = next((i for i in range(r, k) if M[i][c]), None)
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]; inv = pow(M[r][c], -1, p); M[r] = [x * inv % p for x in M[r]]
        for i in range(k):
            if i != r and M[i][c]: f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    free = [c for c in range(m) if c not in piv]; basis = []
    for f in free:
        v = [0] * m; v[f] = 1
        for i, c in enumerate(piv): v[c] = (-M[i][f]) % p
        basis.append(v)
    return [[basis[j][i] for j in range(len(basis))] for i in range(m)]  # m x (m-k)
ok2 = tot2 = 0
for _ in range(200):
    p = rng.choice([5, 7, 13]); k = rng.randint(1, 4); m = k + rng.randint(1, 3)
    A = [[rng.randrange(p) for _ in range(k)] for _ in range(m)]
    if all(int(det([A[i] for i in I])) % p == 0 for I in itertools.combinations(range(m), k)): continue
    B = nullspace_mod(A, p); cs = set(); good = True
    for I in itertools.combinations(range(m), k):
        J = [j for j in range(m) if j not in I]
        dA = int(det([A[i] for i in I])) % p; dB = int(det([B[j] for j in J])) % p if J else 1
        e = perm_sign(list(I) + J)
        if dA == 0:
            good &= dB == 0
        else:
            cs.add(dB * pow(e * dA, -1, p) % p)
    tot2 += 1; ok2 += good and len(cs) == 1 and 0 not in cs
out['complementary_minor_constant_c'] = f'{ok2}/{tot2}'

# 3. vertical coefficient: M(T) = M0 + T M1 + T^2 M2, M0 = 0 on r free coords, q^j U_j (U_j skew, invertible) on torsion blocks
def polydet(Ms, deg):
    n = len(Ms[0]); xs = list(range(deg + 1)); ys = [det([[sum(Ms[d][i][j] * x ** d for d in range(len(Ms))) for j in range(n)] for i in range(n)]) for x in xs]
    # Newton/Lagrange -> coefficients
    coeffs = [Fr(0)] * (deg + 1)
    for i, xi in enumerate(xs):
        num = [Fr(1)]; den = Fr(1)
        for j, xj in enumerate(xs):
            if j == i: continue
            num = [a - xj * b for a, b in zip([Fr(0)] + num, num + [Fr(0)])]; den *= (xi - xj)
        for d in range(deg + 1): coeffs[d] += ys[i] * num[d] / den
    return coeffs
ok3 = 0; T3 = 60; q = 5
for _ in range(T3):
    r = rng.randint(0, 2); blocks = [rng.randint(1, 3) for _ in range(rng.randint(0, 2))]
    n = r + 2 * len(blocks); M0 = [[0] * n for _ in range(n)]; L = 0; prodU = Fr(1); pos = r
    for j in blocks:
        t = rng.choice([1, 2, 3, 4]); M0[pos][pos + 1] = q ** j * t; M0[pos + 1][pos] = -q ** j * t
        L += 2 * j; prodU *= t * t; pos += 2   # a plane of exponent q^j has dim W_j = 2, so it adds 2j to L
    M1 = [[rng.randint(-4, 4) for _ in range(n)] for _ in range(n)]; M2 = [[rng.randint(-4, 4) for _ in range(n)] for _ in range(n)]
    c = polydet([M0, M1, M2], 2 * n)
    Hf = det([[M1[i][j] for j in range(r)] for i in range(r)]) if r else Fr(1)
    ok3 += c[r] == Hf * q ** L * prodU
out['vertical_coefficient'] = f'{ok3}/{T3}'

# 4a. Cassels-Tate table: residues of integers, kappa = delta/D, and boxed right side (-1)^k Sha_q' Tam / T^2 (Sha_q'=1)
rows = [  # curve, q, integer, delta, D, kappa, V, k=dim Sel_q, Tam, tors
    ('389a1', 5, -3, 2, 2, 1, 1, 2, 1, 1), ('2834d1', 5, -20559, 1, 1, 1, 1, 2, 1, 1), ('2834d1', 5, -2048, 2, 2, 1, 1, 2, 1, 1),
    ('196794cd1', 5, 44452, 2, 3, 4, 4, 3, 4, 1), ('196794cd1(root7)', 5, -91164, 1, 4, 4, 4, 3, 4, 1),
    ('53295337.a1', 3, 5507, 2, 2, 1, 1, 4, 1, 1), ('1050c1', 11, 2, 2, 1, 2, 1, 0, 8, 2)]
ct = []
for c, qq, I, d, D, kap, V, k, tam, T in rows:
    res = I % qq; kp = d * pow(D, -1, qq) % qq; rhs = (-1) ** k * tam * pow(T * T, -1, qq) % qq
    ct.append(dict(curve=c, q=qq, integer_mod_q=res, delta_ok=res == d, kappa_ok=kp == kap, kappaV=kap * V % qq, rhs=rhs, boxed_ok=kap * V % qq == rhs))
ct.append(dict(curve='1141a1', q=5, integer_mod_q=1955 % 5, rhs_tam_divisible=True, boxed_ok=1955 % 5 == 0))
out['cassels_tate_table'] = ct
out['vertical_t2'] = {'2834d1': (4 * 1) * pow(4 * 1, -1, 5) % 5, '196794cd1': (1 * 4) * pow(1 * 1, -1, 5) % 5,
                      'note': 't^2 = (c_r/25) det H / (c_{r+2} det H_MW); t in {1,4} <=> t^2=1, t in {2,3} <=> t^2=4'}
# 4b. 1058c1
G2 = [[34, 6], [6, 13]]; Pub = [[33, 105], [105, 83]]; m = 125
d1 = (G2[0][0] * G2[1][1] - G2[0][1] ** 2) % m; d2 = (Pub[0][0] * Pub[1][1] - Pub[0][1] ** 2) % m
x2 = d2 * pow(d1, -1, m) % m; roots = [x for x in range(m) if x * x % m == x2]
out['1058c1'] = dict(det_G_over_2=d1, det_published=d2, ratio=x2, sqrt_ratio_mod125=roots, det_A_pm12=(12 in roots and 113 in roots),
                     squares_mod5=[d1 % 5 in (1, 4), d2 % 5 in (1, 4)])
# 4b'. 53295337.a1 local cube-class rows at 13,31,193,769 for P,Q,A1,A2 (Codex lower_bound/selmer.json); determinant only --
#      the descent classes A1,A2 themselves were NOT independently recomputed in this audit.
rows3 = [[1, 2, 0, 1], [1, 0, 0, 1], [1, 0, 2, 0], [0, 2, 1, 2]]
d3 = int(det(rows3)); out['sel3_rows_det'] = dict(det=d3, mod3=d3 % 3, note='nonzero mod 3 => the 4 classes are independent IF the rows are correct')
# 4c. Kolyvagin densities vs the 38 observed pairs (26 / 4 / 8)
exp_ = [Fr(16, 25), Fr(4, 25), Fr(1, 5)]; obs = [26, 4, 8]
chi2 = sum((o - 38 * float(e)) ** 2 / (38 * float(e)) for o, e in zip(obs, exp_))
out['kolyvagin_density'] = dict(expected=[str(e) for e in exp_], singleton=str(Fr(4, 5) * Fr(24, 25)), observed=obs, chi2=round(chi2, 3),
                                chi2_p_value_2df=round(math.exp(-chi2 / 2), 3))
print(json.dumps(out, indent=1)); json.dump(out, open('D_algebra.json', 'w'), indent=1)
