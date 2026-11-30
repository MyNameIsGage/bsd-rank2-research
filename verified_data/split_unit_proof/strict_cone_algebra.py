"""Exact checks of the local tame relation and finite-lattice index calculation.

The finite modules below are abstract examples. They are not curve models,
global Selmer complexes, constructions of zeta elements, or tests of analytic
congruences. Run with Python 3 and no extra dependencies.
"""

from fractions import Fraction
from math import lcm, prod


def det(columns):
    (a, b), (c, d) = columns
    return a * d - b * c


def residue(value, q):
    return value.numerator * pow(value.denominator, -1, q) % q


def check_tame_relation(q, r):
    """Use the group basis of F_q[C_q], with inertia acting by gamma."""
    assert (r - 1) % (q * q) == 0
    norm_r = [0] * q
    for i in range(r):
        norm_r[i % q] += 1
    assert [x % q for x in norm_r] == [1] + [0] * (q - 1)
    assert r % q == 1

    # For the split mod-q representation, choose F in the ray kernel.
    # The residual H^0 Bockstein is the epsilon-coordinate on inertia.
    # The H^1 Bockstein is the signed epsilon-coordinate of the defect
    # of the relation F tau = tau^r F, mapped to the H^2 generator.
    for a in range(q):
        for b in range(q):
            # Values in k[epsilon]/epsilon^2, written constant-term first.
            left = (a + b, 0)
            right = (r * b + a, (r * (r - 1) // 2) * b + r * a)
            defect = tuple((x - y) % q for x, y in zip(left, right))
            assert defect == (0, -a % q)


def check_lattice(q, orders, columns, torsion_order, torsion_image):
    """Map Z^2 plus cyclic torsion to D x one bad component group."""
    n1, n2, component_order = orders
    p_column, q_column = columns
    zero = (0, 0, 0)

    def reduce_point(a, b, u=0):
        return tuple(
            (a * p + b * z + u * h) % order
            for p, z, h, order in zip(p_column, q_column, torsion_image, orders)
        )

    assert reduce_point(0, 0, torsion_order) == zero and torsion_order % q
    # Column Hermite basis (m,0), (s,n) for the free kernel B'.
    exponent = lcm(*orders)
    m = next(i for i in range(1, exponent + 1) if reduce_point(i, 0) == zero)
    first_line = {reduce_point(i, 0): i for i in range(m)}
    n, s = next(
        (j, first_line[reduce_point(0, -j)])
        for j in range(1, exponent + 1)
        if reduce_point(0, -j) in first_line
    )
    kernel = ((m, 0), (s, n))
    d = det(kernel)
    free_image = {reduce_point(a, b) for a in range(m) for b in range(n)}
    assert len(free_image) == d
    image = {
        reduce_point(a, b, u)
        for a in range(m) for b in range(n) for u in range(torsion_order)
    }
    b_index = sum(reduce_point(0, 0, u) in free_image for u in range(torsion_order))
    j_index = prod(orders) // len(image)
    weight = Fraction(j_index, torsion_order * b_index)
    assert weight * Fraction(d, n1 * n2) == Fraction(component_order, torsion_order**2)

    v = tuple(column[:2] for column in columns)
    w = det(v) % q
    predicted = residue(Fraction(component_order * w * w, torsion_order**2), q)
    if w == 0 or component_order % q == 0:
        # J annihilates every integral height determinant on this stratum.
        assert j_index % q == 0 and predicted == 0
        return j_index, w, predicted, "cokernel"

    assert all(x % q == 0 for vector in kernel for x in vector)
    s_columns = []
    for a, b in kernel:
        assert reduce_point(a, b) == zero
        s_columns.append(tuple(
            (p * a + z * b) // size for p, z, size in zip(*v, (n1, n2))
        ))
    heights = [tuple(det((u, local_s)) for u in v) for local_s in s_columns]
    assert det(heights) == Fraction(det(v) ** 2 * d, n1 * n2)
    assert residue(weight * det(heights), q) == predicted
    return j_index, w, predicted, "Weil determinant"


def main():
    for q, r in ((3, 19), (5, 101), (7, 197)):
        check_tame_relation(q, r)
        n1, n2 = 2 * q, q * q
        for label, c, p_column, q_column, t_image in (
            ("independent", 4, (1, 1, 2), (2, 1, 2), (q, 0, 2)),
            ("nontrivial finite factor", 8, (1, 2, 2), (2, 2, 2), (q, 0, 4)),
            ("dependent", 4, (1, 1, 2), (1, 1 + q, 0), (q, 0, 2)),
            ("q divides component group", q, (1, 1, 1), (2, 1, 0), (q, 0, 0)),
        ):
            result = check_lattice(q, (n1, n2, c), (p_column, q_column), 2, t_image)
            print(f"q={q} v_q(#D)=3 {label}: J={result[0]} w={result[1]} "
                  f"weighted determinant={result[2]} ({result[3]})")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all exact checks execute.")
    main()
