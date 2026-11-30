"""Verify the three pairs using integer curve arithmetic and the Manin table.

Run from the repository root with python -B verified_data/q_cancel_test/verify_pairs.py.
The pair search in find_primes.gp uses PARI point counts and direct modular
symbols. This replay shares its curve, normalized plus eigensymbol and generators.
"""

import json
from pathlib import Path
import sys

VERIFIED = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VERIFIED / "lifting_test"))
from verify_second import DATA, P, Q, add, check_split, formal_coordinate, mul, point_count
from verify_theta import TABLE, ray_moments


# Second prime, primitive root, point count, [m]P and [m]Q, quadratic moment.
# Here m is the prime-to-q part of the group order.
SECOND = {
    7: (1655123, 2, 1655906, ((1629095, 738668), (584498, 746820)), 5),
    11: (4080847, 3, 4079636, ((2257139, 3080225), (3561752, 3108706)), 9),
    13: (8089693, 2, 8089185, ((3205001, 1857172), (3092405, 682507)), 5),
}
FIRST = {7: (7, 6), 11: (2, 9), 13: (3, 6)}  # generator and moment
EXPECTED_ALPHA = {7: 4, 11: 1, 13: 9}


def verify_ray(q, r, g, order, basis, expected_h, table, inverses):
    assert (r - 1) % (q*q) == 0
    check_split(q, r, basis)  # primality, curve equations and independent order-q points
    assert point_count(r) == order
    m, remainder = divmod(order, q*q)
    assert remainder == 0 and m % q
    images = tuple(mul(m, point, lambda u, v: add(u, v, r)) for point in (P, Q))
    assert images == basis
    bins, moments = ray_moments(q, r, g, table, inverses)
    # ray_moments uses g-1. The inverse-generator expansion replaces
    # [Y^2] by [Y^2]+[Y]; here the linear coefficient vanishes.
    assert moments == [0, 0, expected_h]
    print(f"q={q} r={r} g={g} group_order={order} torsion_basis={basis}")
    print(f"  plus_bins={bins} moments={moments}", flush=True)
    return moments[2]


def zero_control(table, inverses):
    q, r, g = 7, 1692167, 7
    basis = ((1318676, 245959), (1248031, 1381686))
    check_split(q, r, basis)
    order = point_count(r)
    m, remainder = divmod(order, q*q)
    assert order == 1690255 and (r-1) % (q*q) == remainder == 0 and m % q
    A, B = (mul(m, point, lambda u, v: add(u, v, r)) for point in (P, Q))
    assert A is not None and add(A, A, r) == B
    # Q-2P has zero image locally at r, but nonzero image at q.
    n_q = point_count(q)
    assert (formal_coordinate(Q, q, n_q) - 2*formal_coordinate(P, q, n_q)) % q
    bins, moments = ray_moments(q, r, g, table, inverses)
    assert moments == [0, 0, 0]
    print(f"q={q} r={r} zero control bins={bins} moments={moments}")


def run():
    source = json.loads(TABLE.read_bytes())
    assert source["level"] == 389 and source["model"] == [0, 1, 1, -2, 0]
    assert source["common_denominator"] == 1 and source["plus_component_period"]
    table = source["numerators"]
    inverses = [0] + [pow(x, -1, 389) for x in range(1, 389)]
    for q, r1, order1, basis1 in DATA:
        g1, expected_h1 = FIRST[q]
        r2, g2, order2, basis2, expected_h2 = SECOND[q]
        assert r1 != r2
        h1 = verify_ray(q, r1, g1, order1, basis1, expected_h1, table, inverses)
        h2 = verify_ray(q, r2, g2, order2, basis2, expected_h2, table, inverses)
        n_q = point_count(q)
        assert n_q % q and h1 and h2
        lambdas = tuple(formal_coordinate(point, q, n_q) for point in (P, Q))
        alpha = h1 * pow(h2, -1, q) % q
        assert alpha == EXPECTED_ALPHA[q] and (h1-alpha*h2) % q == 0
        t1 = tuple(h1*v % q for v in lambdas)
        t2 = tuple(h2*v % q for v in lambdas)
        combined = tuple(-alpha*v % q for v in t2)
        assert any(t1) and any(combined)
        assert all((a+b) % q == 0 for a, b in zip(t1, combined))
        print(f"  lambda={lambdas} alpha={alpha} tame_c2={t2} "
              f"paired_tame=({t1}, {combined})", flush=True)
    zero_control(table, inverses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all checks execute.")
    run()
