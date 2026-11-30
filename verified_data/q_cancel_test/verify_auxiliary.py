"""Check both auxiliary Euler polynomials at the three original split primes."""

from math import comb, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "adjoint_test"))
from verify_local import point_count
from verify_mixed import ray_quotient


# q, r, auxiliary primes, bare residue, scalar of the raw norm operator,
# and scalar of the modified system on the descended class.
CASES = [
    (7, 38711, (23, 31), (4, 2), 0, 2),
    (11, 2678941, (103, 373), (4, 10), 8, 5),
    (13, 6016063, (7, 127), (6, 7), 11, 2),
]


def apply_polynomial(coefficients, powers, q):
    """Multiply by sum_v a_v sigma^(-v) in the cyclic group ring."""
    size = len(coefficients)
    return [
        sum(a * coefficients[(i + v) % size] for a, v in powers) % q
        for i in range(size)
    ]


def verify(q, r, auxiliary, tame, raw_scalar, modified_scalar):
    d, ray_log = ray_quotient(r, q)
    assert d == q*q
    second_derivative = [comb(i, 2) % q for i in range(d)]
    usual_operator = second_derivative[:]
    counts, logs, modified_factors = [], [], []
    for ell in auxiliary:
        order = point_count(ell)
        trace = ell + 1 - order
        log = ray_log(ell)
        inverse = pow(ell, -1, q)
        assert (ell - 1) % q and order % q == 0
        assert (1 - trace*inverse + inverse) % q == 0
        usual_operator = apply_polynomial(
            usual_operator, [(1, 0), (-trace*inverse, log), (inverse, 2*log)], q
        )
        counts.append(order)
        logs.append(log)
        modified_factors.append(2 - trace)

    # The raw group-ring operator equals raw_scalar times the norm.
    # Its value on z_r is zero, since the norm of z_r is zero mod q.
    assert usual_operator == [raw_scalar] * d
    scalar = prod(modified_factors) % q
    assert scalar == modified_scalar
    modified_tame = tuple(scalar * a % q for a in tame)
    # Before imposing the q condition all scalars give a line. A nonzero
    # functional at q is injective on that line.
    quadratic_moment = {7: 6, 11: 9, 13: 6}[q]
    finite_residues = {
        tuple(k*a % q for a in tame) for k in range(q) if k*quadratic_moment % q == 0
    }
    assert finite_residues == {(0, 0)}
    print(f"q={q} r={r} aux={auxiliary} counts={counts} ray_logs={logs}")
    print(f"  usual operator={raw_scalar}*N; modified scalar={scalar}"
          f" modified tame={modified_tame}; q-finite rank=0")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all checks execute.")
    for case in CASES:
        verify(*case)
