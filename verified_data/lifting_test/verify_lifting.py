"""Check the local lifting obstruction for the three specified adjoint classes.

Run with python -B. The tracked adjoint verifier supplies the ordered E[q]
bases and arithmetic-Frobenius Kummer evaluations. This script tests the
tame relation on attempted cocycles using affine matrices over F_q.
"""

from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "adjoint_test"))
from verify_local import ROWS, kummer_by_pairings


def multiply(a, b, q):
    return [[sum(x*y for x, y in zip(row, col)) % q for col in zip(*b)] for row in a]


def matrix_power(a, n, q):
    result = [[int(i == j) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n & 1:
            result = multiply(result, a, q)
        a = multiply(a, a, q)
        n //= 2
    return result


def affine_matrix(c, top, bottom):
    """[[I,c],[0,I]] acting on V with translation (top,bottom)."""
    return [
        [1, 0, *c[0], top[0]],
        [0, 1, *c[1], top[1]],
        [0, 0, 1, 0, bottom[0]],
        [0, 0, 0, 1, bottom[1]],
        [0, 0, 0, 0, 1],
    ]


def verify(q, r, basis):
    _, _, p, s = kummer_by_pairings(q, r, basis)
    x = ((2, 2), (5, 5)) if q == 7 else ((1, 0), (0, q - 1))
    # Unknown Frobenius digit and trial upper-cochain values cancel in the
    # relation. These choices exercise the blocks and carry no arithmetic claim.
    y = ((1, 3), (2, -1))
    tau = affine_matrix(x, (3, 1), (0, 0))
    tau_r = matrix_power(tau, r, q)
    obstructions = {}
    for a, b in product(range(q), repeat=2):
        v = tuple((a*i + b*j) % q for i, j in zip(p, s))
        frob = affine_matrix(y, (2, 4), v)
        left = multiply(tau_r, frob, q)
        right = multiply(frob, tau, q)
        defect = [[(i-j) % q for i, j in zip(row, other)]
                  for row, other in zip(left, right)]
        xv = tuple(sum(i*j for i, j in zip(row, v)) % q for row in x)
        expected = [[0]*5 for _ in range(5)]
        expected[0][4], expected[1][4] = xv
        assert defect == expected
        obstructions[a, b] = xv

    kernel = {coeff for coeff, value in obstructions.items() if value == (0, 0)}
    assert obstructions[1, 0] != (0, 0) and obstructions[0, 1] != (0, 0)
    expected_kernel = {((2*b) % 7, b) for b in range(7)} if q == 7 else {(0, 0)}
    assert kernel == expected_kernel
    print(f"q={q} r={r} obstruction(P)={obstructions[1, 0]} "
          f"obstruction(Q)={obstructions[0, 1]} local_kernel_size={len(kernel)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all checks execute.")
    for q, r, basis, _ in ROWS:
        verify(q, r, basis)
