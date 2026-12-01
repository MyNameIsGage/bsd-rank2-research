"""Validate discovery receipt arithmetic, local group data and coverage without PARI."""
import json
from math import comb, isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]


def read(path):
    return json.loads(path.read_bytes())


def timed_probe(label):
    result = read(HERE / f"{label}.json")
    limit = result["deadline_seconds"]
    assert limit == 75 and 0 <= result["seconds"] < limit, label
    return result


def valuation(value, prime):
    if not value:
        raise ValueError("The zero residue has no exact finite valuation.")
    exponent = 0
    while value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


def prime_integer(n):
    if n <= 2:
        return n == 2
    return n % 2 == 1 and all(n % d for d in range(3, isqrt(n) + 1, 2))


def determinant(rows, q):
    (a, b), (c, d) = rows
    return (a * d - b * c) % q


def point_count(model, prime):
    """Count the two roots in y using their quadratic discriminant."""
    a1, a2, a3, a4, a6 = model
    count = 1  # The point at infinity.
    for x in range(prime):
        rhs = ((x + a2) * x + a4) * x + a6
        discriminant = ((a1 * x + a3)**2 + 4 * rhs) % prime
        if discriminant == 0:
            count += 1
        elif pow(discriminant, (prime - 1) // 2, prime) == 1:
            count += 2
    return count


def verify_g1():
    # These are the two selected primes and the determinant reported in each field.
    expected = {
        3: (13, 31, 1),
        37: (15541, 17539, 5),
        41: (11399, 16319, 9),
        1009: (2451871, 2909957, 944),
        49003: (16581439129, 96710948717, 7948),
    }
    receipt = timed_probe("G1")
    for q, (first, second, det) in expected.items():
        model = [1, -1, 0, 94, 9] if q == 3 else [0, 1, 1, -2, 0]
        limit, rows, reported = receipt[f"q{q}"]
        assert limit == (100 if q == 3 else 2_400_000) and prime_integer(q)
        assert [record[0] for record in rows] == [first, second]
        for place, order, coordinates in rows:
            assert prime_integer(place) and place <= 1 + 2*q*limit
            assert valuation(place - 1, q) == valuation(order, q) == 1
            assert (place + 1 - order)**2 <= 4*place
            assert coordinates[0] == 1 and 0 <= coordinates[1] < q
            if place < 20_000:
                assert point_count(model, place) == order
        assert determinant([record[2] for record in rows], q) == reported == det != 0
        if q in (37, 41):
            further = read(HERE / "strict_pairs" / f"q{q}.json")
            assert further["primes"] == [first, second] and further["determinant"] == det
            assert [r[3:5] for r in further["local_rows"]] == [r[2] for r in rows]
            assert further["full_digit"] == {37: 36, 41: 22}[q]
            assert further["weight_normalized_ratio"] == 1

    previous = DATA / "kurihara_length2_codex_audit"
    selmer = read(previous / "selmer4/result.json")
    assert selmer["passed"] and selmer["rank_13_31"] == 2 and selmer["all_rank"] == 4
    for place, _, coordinates in receipt["q3"][1]:
        assert selmer["local_rows"][str(place)]["classes"][:2] == coordinates
    symbol = read(previous / "discovery/D2a-result.json")
    assert symbol["primes"] == [13, 31] and symbol["mixed_integer"] == -15
    assert symbol["mixed_integer"] % 3 == symbol["delta_mod3"] == 0


def verify_g2():
    receipt = timed_probe("G2")
    model = [1, 0, 0, -27, 94]
    delta, conductor, tam, kodaira_163, lower, upper, torsion, trace, components, trace_two = receipt["geometry"]
    assert (delta, conductor, tam, kodaira_163) == (-7**5 * 163, 7 * 163, 5, 5)
    assert (lower, upper, torsion, trace, components, trace_two) == (2, 2, 1, -3, 1, -1)
    assert pow((trace_two**2 - 8) % 5, 2, 5) == 4
    assert 6 - point_count(model, 5) == trace

    places, orders, generators, first, second, det = receipt["local"]
    assert places == [71, 311] and generators == [7, 17]
    assert orders == [point_count(model, place) for place in places] == [80, 280]
    for place, order, generator in zip(places, orders, generators):
        assert valuation(order, 5) == 1
        assert len({pow(generator, i, place) for i in range(place - 1)}) == place - 1
    assert [first, second] == [[4, 0], [1, 3]] and determinant([first, second], 5) == det == 2
    n, integer, digit = receipt["tame"]
    assert n == prod(places) == 22081 and integer == 1955 and digit == integer % 5 == 0

    previous_alpha = previous_coefficient = 0
    expected = {25: (7, 0), 125: (32, 0), 625: (407, 375), 3125: (2907, 2875)}
    for modulus, (expected_alpha, expected_coefficient) in expected.items():
        depth, alpha, coefficient, reported_valuation = receipt[f"cyclotomic{modulus}"]
        assert depth == 5 * modulus and (alpha, coefficient) == (expected_alpha, expected_coefficient)
        assert alpha % 5 and (alpha**2 - trace * alpha + 5) % modulus == 0
        if previous_alpha:
            assert alpha % (modulus // 5) == previous_alpha
        assert coefficient % (modulus // 5) == previous_coefficient
        assert (valuation(coefficient, 5) if coefficient else -1) == reported_valuation
        previous_alpha, previous_coefficient = alpha, coefficient

    regulator_rows = receipt["regulator"]
    assert len(regulator_rows) == 2 and [row[1] for row in regulator_rows] == [9, 10]
    for val, precision, normalized_regulator in regulator_rows:
        assert precision >= 5 and normalized_regulator == 2050
        assert val == valuation(normalized_regulator, 5) == 2
    euler = (1 - pow(trace, -1, 5))**2 % 5
    assert euler == 4
    assert valuation(previous_coefficient, 5) - valuation(normalized_regulator, 5) - valuation(tam, 5) == 0

    tam, places, gens, first, second, det, mixed, digit = timed_probe("G2control")["control"]
    assert (tam, places, gens) == (1, [41, 61], [6, 2])
    assert [first, second] == [[3, 2], [0, 2]] and determinant([first, second], 5) == det == 1
    assert mixed == -6 and mixed * pow(2, -1, 5) % 5 == digit == 2


def verify_cofactors():
    cases = timed_probe("Cofactors")["cases"]
    expected = {(p, k) for p in (3, 5, 7) for k in range(1, 7)}
    assert len(cases) == len(expected) and {(p, k) for p, k, *_ in cases} == expected
    singular = {3: 0, 5: 0, 7: 0}
    for prime, rank, minor_count, singular_count, edge_count in cases:
        m = rank + 2
        assert minor_count == comb(m, rank) and edge_count == m * 2**(m - 1)
        assert 0 <= singular_count < minor_count
        singular[prime] += singular_count
    assert singular == {3: 26, 5: 14, 7: 10}
    assert sum(row[2] for row in cases) == 249 and sum(row[4] for row in cases) == 5364


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the arithmetic receipts.")
    verify_g1()
    verify_g2()
    verify_cofactors()
    print("G1, G2, the matched control, and all 18 cofactor cases passed.")
