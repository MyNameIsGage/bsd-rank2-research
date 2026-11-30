"""Test the bare second derivative on the three eligible split-prime inputs.

Run with python -B. Point/order witnesses are from higher_split_witnesses.json
in the historical authoring tree. Curve arithmetic and splitting tests reuse
the tracked b81ed65 verifiers. Group-ring examples are algebraic controls.
"""

from fractions import Fraction
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "adjoint_test"))
from verify_local import add, point_count
from verify_mixed import check_split, ray_quotient


# (q, r, order, basis). The point count is independently re-enumerated.
DATA = [
    (7, 38711, 38906, ((35751, 4815), (22176, 19680))),
    (11, 2678941, 2677367, ((1866133, 390172), (1520681, 637453))),
    (13, 6016063, 6015893, ((3917124, 1879863), (2423992, 2085730))),
]
P, Q = (0, 0), (1, 0)


def mul(n, point, add_points):
    result = None
    while n:
        if n & 1:
            result = add_points(result, point)
        point = add_points(point, point)
        n //= 2
    return result


def rational_add(p, s):
    if p is None or s is None:
        return s if p is None else p
    x, y = p
    u, v = s
    if x == u and y+v == -1:
        return None
    slope = (3*x*x+2*x-2)/(2*y+1) if p == s else (v-y)/(u-x)
    w = slope*slope - 1 - x - u
    return w, slope*(x-w) - y - 1


def formal_coordinate(p, q, n):
    """t([n]P)/q mod q with n=#E(F_q), using exact fractions."""
    x, y = mul(n, tuple(map(Fraction, p)), rational_add)
    t_over_q = -x/(q*y)
    return t_over_q.numerator * pow(t_over_q.denominator, -1, q) % q


def difference(coeff):
    """Multiply a group-ring coefficient vector by sigma-1."""
    return [coeff[j-1] - a for j, a in enumerate(coeff)]


def verify_group_ring(q, d):
    mod = q*q
    # Cyclic coordinate order 1,sigma,...,sigma^(d-1).
    d1 = list(range(d))
    d2 = [comb(j, 2) for j in range(d)]
    assert difference(d1) == [d-1] + [-1]*(d-1)
    sigma_d1 = d1[-1:] + d1[:-1]
    correction = [comb(d, 2)] + [0]*(d-1)
    assert difference(d2) == [c-a for c, a in zip(correction, sigma_d1)]
    assert all(a % mod == 1 for a in difference(difference(d2)))
    # In M=Z[C_d], choose z=(sigma-1)^k. Both k=1 and k=2 satisfy Nz=0
    # integrally with z_1=0. Compute (sigma-1)D2*z and D2*z modulo q.
    for k in (1, 2):
        z = [1] + [0]*(d-1)
        dz = d2[:]
        for _ in range(k):
            z, dz = difference(z), difference(dz)
        assert sum(z) == 0   # Norm action equals augmentation(z) * N.
        if k == 1:
            assert all(a % q == 1 for a in difference(dz))
            # At every sample C_r(X)=(1-X)^2 mod q². Acting by X=sigma^-1
            # on z=x does not give res(z_1)=0. Test the full coefficient vector.
            false_relation_lhs = [z[j] - 2*z[(j+1) % d] + z[(j+2) % d]
                                  for j in range(d)]
            assert any(a % mod for a in false_relation_lhs)
        else:
            assert all(a % q == 1 for a in dz)
            assert all(a % q == 0 for a in difference(dz))


def verify_row(q, r, order, basis):
    check_split(q, r, basis)
    n = point_count(r)
    assert n == order
    d, _ = ray_quotient(r, q)
    assert d == q*q and n % (q*q) == 0
    m = n // (q*q)
    assert m % q != 0
    # The polynomial 1-a_r X/r+X²/r at the new prime uses inverse
    # Frobenius on the field of LOWER conductor. Here that field is Q.
    a = r + 1 - n
    inv_r = pow(r, -1, q*q)
    assert (-a*inv_r % (q*q), inv_r) == ((-2) % (q*q), 1)
    norm_factor = (1 + (1-a)*inv_r) % (q*q)
    assert norm_factor == 0
    verify_group_ring(q, d)

    # The q-primary subgroup has exponent q. Since m is a q-unit,
    # [m] gives an isomorphism E(F_r)/q -> E(F_r)[q] on these inputs.
    images = tuple(mul(m, point, lambda u, v: add(u, v, r)) for point in (P, Q))
    assert images == basis
    n_q = point_count(q)
    assert n_q % q != 0
    logs = tuple(formal_coordinate(point, q, n_q) for point in (P, Q))
    assert logs[0] != 0
    # det(F-rI) = r*#E(F_r), with F-rI divisible by q at a split prime.
    det_first_digit = r*m % q
    assert det_first_digit != 0
    print(f"q={q} r={r} d={d} #E(F_r)={n} a_r={a} "
          f"C_r(1) mod q^2={norm_factor} det((F-rI)/q) mod q={det_first_digit}")
    print(f"  [m](P,Q) = (T1,T2); formal t/q at q={logs}; "
          f"norm-only controls: x noninvariant, x^2 gives N")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all checks execute.")
    for row in DATA:
        verify_row(*row)
