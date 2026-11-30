"""Exact local checks for 389a1. Run with Python 3.10+ and assertions enabled.

The affine model is y²+y=x³+x²−2x. None denotes infinity. The ordered
torsion bases and reference B matrices are from frobenius.gp/obstruction.json
in the level-raising archive. B is used only as a final comparison.
"""

from math import isqrt


# q, r, ordered torsion basis, archived rows of (arithmetic Frobenius−I)/q
ROWS = [
    (7, 281, ((189, 21), (241, 198)), ((3, 6), (0, 2))),
    (11, 258919, ((253048, 201853), (44898, 171146)), ((8, 3), (2, 1))),
    (13, 203659, ((174549, 93054), (142681, 125547)), ((7, 8), (4, 7))),
]


def is_prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n) + 1))


def rhs(x):
    return x * (x + 2) * (x - 1)


def point_count(p):
    # For each x, count the two, one or zero roots of (2y+1)^2=1+4*rhs(x).
    square = bytearray(p)
    for y in range(1, (p + 1) // 2):
        square[y * y % p] = 1
    n = 1
    for x in range(p):
        d = (1 + 4 * rhs(x)) % p
        n += 1 if d == 0 else 2 * square[d]
    return n


def negate(P, p):
    return None if P is None else (P[0], (-1 - P[1]) % p)


def chord(P, Q, p):
    """Return P+Q and the slope (None for a vertical chord); P,Q are affine."""
    x, y = P
    u, v = Q
    if x != u:
        slope = (v - y) * pow(u - x, -1, p) % p
    elif (y + v + 1) % p == 0:
        return None, None
    else:
        slope = (3 * x * x + 2 * x - 2) * pow(2 * y + 1, -1, p) % p
    x3 = (slope * slope - 1 - x - u) % p
    return (x3, (slope * (x - x3) - y - 1) % p), slope


def add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    return chord(P, Q, p)[0]


def multiples(P, q, p):
    points = [None]
    for _ in range(q):
        points.append(add(points[-1], P, p))
    assert points[-1] is None and len(set(points[:-1])) == q
    return points[:-1]


class BadShift(Exception):
    """A Miller line or denominator vanishes at the selected evaluation point."""


def miller(P, q, U, p):
    """Evaluate f_{q,P} at U using line/vertical quotients."""
    if U is None:
        raise BadShift

    def line_step(A, B):
        C, slope = chord(A, B, p)
        if C is None:
            numerator, denominator = U[0] - A[0], 1
        else:
            numerator = U[1] - A[1] - slope * (U[0] - A[0])
            denominator = U[0] - C[0]
        if numerator % p == 0 or denominator % p == 0:
            raise BadShift
        return C, numerator * pow(denominator, -1, p) % p

    A, f = P, 1
    for bit in bin(q)[3:]:
        A, line = line_step(A, A)
        f = f * f * line % p
        if bit == "1":
            A, line = line_step(A, P)
            f = f * line % p
    assert A is None
    return f


def translated_ratio(A, U, S, q, p):
    """f_A(U+S)/f_A(S), evaluation on a degree-zero divisor representing U."""
    a = miller(A, q, add(U, S, p), p)
    b = miller(A, q, S, p)
    return a * pow(b, -1, p) % p


def kummer_by_pairings(q, r, basis):
    """Weil pairing fixes the basis of mu_q; reduced Tate pairings give k(F)."""
    T1, T2 = basis
    P, Q = (0, 0), (1, 0)
    # Shift away from the supports of the Miller functions. Choose the first
    # admissible point in order of x, using one square root per x.
    roots = {y * y % r: y for y in range((r + 1) // 2)}
    for x in range(r):
        root = roots.get((1 + 4 * rhs(x)) % r)
        if root is None:
            continue
        S = (x, (root - 1) * pow(2, -1, r) % r)
        try:
            e12 = translated_ratio(T1, T2, S, q, r)
            e21 = translated_ratio(T2, T1, negate(S, r), q, r)
            zeta = e12 * pow(e21, -1, r) % r
            logs = {pow(zeta, j, r): j for j in range(q)}
            assert len(logs) == q and pow(zeta, q, r) == 1
            columns = []
            for U in (T1, T2, P, Q):
                # <T_i,U>_Tate = e_q(T_i, (F-1)(U/q)).
                a, b = [
                    logs[pow(translated_ratio(T, U, S, q, r), (r - 1) // q, r)]
                    for T in basis
                ]
                columns.append(((-b) % q, a))
            return columns
        except BadShift:
            continue
    raise ValueError("No admissible shift found")


def check_row(q, r, basis, expected_B):
    assert is_prime(q) and is_prime(r) and r != 389 and (r - 1) % q == 0
    for x, y in basis:
        assert (y * y + y - rhs(x)) % r == 0
    first, second = [multiples(T, q, r) for T in basis]
    assert len({add(A, B, r) for A in first for B in second}) == q * q
    n = point_count(r)
    a_r = r + 1 - n
    assert n % (q * q) == 0 and n % (q ** 3) != 0

    c1, c2, kP, kQ = kummer_by_pairings(q, r, basis)
    B = tuple(zip(c1, c2))
    assert B == expected_B
    assert (B[0][0] + B[1][1]) % q == ((r - 1) // q) % q
    assert (c1[0] * c2[1] - c1[1] * c2[0]) % q == n // (q*q) % q

    # On the self-dual elliptic lattice the integral Kato factor is
    # C_r(X)=1-(a_r/r)X+X²/r in the inverse-Frobenius norm relation.
    # Q_r=(C_r(X)-C_r(1))/(X-1). At a split row F^{-1}=I, r=1 mod q,
    # and C_r mod q=(X-1)². The untwisted polynomial has the same reduction.
    inv_r = pow(r, -1, q)
    assert ((1 - a_r * inv_r + inv_r) % q) == 0
    Q1 = (2 - a_r) * inv_r % q
    assert Q1 == (2 * r - a_r) % q == 0
    # Selected tame inertia X=c(tau) in the published basis. The q=7
    # matrix is from the rational full-level eigenform (joint7/first_digits);
    # for 11 and 13 it specifies an all-positive weak mod-q² character
    # via the archived isomorphism onto tame inertia (signed_lengths).
    X = ((2, 2), (5, 5)) if q == 7 else ((1, 0), (0, q - 1))
    kind = "rational eigenform" if q == 7 else "weak positive character"
    # With orientation (tame inertia, arithmetic Frobenius), the degree-two
    # cup gives X*k(F). This also equals d(tau F)-d(tau)-d(F) for the
    # pointwise product d(g)=c(g)k(g), since k(tau)=0 and W is trivial here.
    cups = [tuple((a*v[0] + b*v[1]) % q for a, b in X) for v in (kP, kQ)]
    det_k = (kP[0] * kQ[1] - kP[1] * kQ[0]) % q
    assert det_k and all(col != (0, 0) for col in cups)
    n_q = point_count(q)
    assert n_q % q != 0 and 388 % q != 0
    print(f"q={q} r={r} #E(F_r)={n} a_r={a_r} rational_q_torsion={q*q}")
    print(f"  B={B} kP(F)={kP} kQ(F)={kQ} det(kP,kQ)={det_k}")
    print(f"  X={X} ({kind}) H^2 cup columns={cups}")
    print(f"  Q_r(1) mod q={Q1} #E(F_q)={n_q} (389-1) mod q={388 % q}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all checks execute.")
    for row in ROWS:
        check_row(*row)
