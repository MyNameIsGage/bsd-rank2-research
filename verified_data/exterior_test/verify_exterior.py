"""Exact local exterior-algebra checks on the board's three split-prime bases.

Coordinates 0,1 evaluate a local cocycle at arithmetic Frobenius and 2,3
at a fixed generator of tame q-inertia. The bivectors below are local test
inputs. They are not Euler-system elements or global Selmer classes.
"""

from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "adjoint_test"))
from verify_local import ROWS, kummer_by_pairings


BASIS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
F1, F2, S1, S2 = BASIS


def det(left, right, q):
    return (left[0] * right[1] - left[1] * right[0]) % q


def contraction_residue(terms, functional, q):
    """Project the contraction of a sum of scalar multiples of x wedge y."""
    result = [0, 0]
    for coefficient, x, y in terms:
        fx, fy = functional(x), functional(y)
        for j in range(2):
            result[j] += coefficient * (fx * y[j + 2] - fy * x[j + 2])
    return tuple(value % q for value in result)


def column_rank(columns, q):
    if det(*columns, q):
        return 2
    return int(any(any(column) for column in columns))


def comparison_ranks(q):
    # In ascending powers the quotient Q(X) = X - 1. Multiply back and
    # verify the coefficients of the residual Euler polynomial (1-X)^2.
    quotient = (-1, 1)
    coefficients = [0, 0, 0]
    for i, a in enumerate((-1, 1)):
        for j, b in enumerate(quotient):
            coefficients[i + j] += a * b
    assert [a % q for a in coefficients] == [1, (-2) % q, 1]

    def matrix_difference(matrix, vector):
        return tuple((a * vector[0] + b * vector[1] - vector[i]) % q
                     for i, (a, b) in enumerate(matrix))

    plane = list(product(range(q), repeat=2))
    ranks = []
    for frobenius in (((1, 0), (0, 1)), ((1, 1), (0, 1))):
        (a, b), (c, d) = frobenius
        assert (a * d - b * c) % q == 1
        inverse = ((d, -b), (-c, a))
        finite_relations = {matrix_difference(frobenius, v) for v in plane}
        invariants = {v for v in plane if matrix_difference(frobenius, v) == (0, 0)}
        # Q(F^{-1})=F^{-1}-I. Check the induced map on coinvariants,
        # including the full kernel in the nonidentity unipotent control.
        image = {matrix_difference(inverse, v) for v in plane}
        kernel = {v for v in plane if matrix_difference(inverse, v) == (0, 0)}
        assert finite_relations <= kernel and image <= invariants
        rank = column_rank([matrix_difference(inverse, e) for e in ((1, 0), (0, 1))], q)
        assert len(image) == q**rank
        if b:
            assert finite_relations == kernel and image == invariants
        ranks.append(rank)
    assert ranks == [0, 1]
    return ranks


def check(q, r, basis):
    # Reuse the board's finite-field Miller computation for these two inputs.
    _, _, p_eval, q_eval = kummer_by_pairings(q, r, basis)
    kummer_det = det(p_eval, q_eval, q)
    assert kummer_det != 0
    ordinary_ranks = comparison_ranks(q)

    # Testing every basis bivector suffices by linearity in the source.
    for x, y in combinations(BASIS, 2):
        d = det(x[2:], y[2:], q)
        for a, b in product(range(q), repeat=2):
            residue = contraction_residue([(1, x, y)],
                                          lambda v: a * v[2] + b * v[3], q)
            assert residue == (-b * d % q, a * d % q)

    # Orient the local scalar functional as det(tame value, Kummer value).
    # Test every possible singular minor, including zero.
    for d in range(q):
        terms = [(2, F1, F2), (3, F1, S2), (d, S1, S2)]
        columns = [contraction_residue(terms, lambda v: det(v[2:], k, q), q)
                   for k in (p_eval, q_eval)]
        assert columns == [tuple(d * t % q for t in k) for k in (p_eval, q_eval)]
        assert det(*columns, q) == d * d * kummer_det % q

    # The mixed minor is independent of the pure singular minor. These local
    # examples have zero pure singular minor but realize all three possible
    # ranks using the two Frobenius-coordinate functionals instead.
    mixed_examples = ([(1, F1, F2)], [(1, F1, S1)], [(1, F1, S1), (1, F2, S2)])
    mixed_ranks = []
    for terms in mixed_examples:
        columns = [contraction_residue(terms, lambda v: v[j], q) for j in (0, 1)]
        mixed_ranks.append(column_rank(columns, q))
        assert all(contraction_residue(terms, lambda v: v[j], q) == (0, 0)
                   for j in (2, 3))
    assert mixed_ranks == [0, 1, 2]

    # A size-two unipotent block fixes its area, but its fixed line has no
    # nonzero bivector. This checks the obstruction to descending by taking
    # invariants of an ordinary exterior power.
    def generator(v):
        return ((v[0] + v[1]) % q, v[1])

    fixed = [v for v in product(range(q), repeat=2) if generator(v) == v]
    assert fixed == [(i, 0) for i in range(q)]
    assert det(generator((1, 0)), generator((0, 1)), q) == 1

    print(f"q={q} r={r} Kummer(P,Q)={p_eval},{q_eval} det={kummer_det}; "
          f"{6*q*q} basis/covector checks; mixed ranks={mixed_ranks}; "
          f"Q(F^-1) ranks (split,unipotent)={ordinary_ranks}; "
          f"invariant line size={len(fixed)}, invariant area=1")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all checks execute.")
    for q, r, basis, _ in ROWS:
        check(q, r, basis)
