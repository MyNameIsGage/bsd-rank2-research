"""Compare independently generated data with commit 317c1b9, from any directory."""

import json
import subprocess
from fractions import Fraction
from math import comb, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PIN = "317c1b97ee605bde778bcd784b9eebaa24bffca8"
POINTS = ((Fraction(0), Fraction(0)), (Fraction(1), Fraction(0)))


def pinned(name):
    blob = subprocess.check_output(
        ["git", "show", f"{PIN}:verified_data/mt_converse/{name}.jsonl"], cwd=ROOT
    )
    return [json.loads(line) for line in blob.splitlines()]


def key(row):
    return row["q"], row["r"], row["g"]


def point_add(P, Q, modulus=None):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u:
        if ((y + v + 1) % modulus if modulus else y + v + 1) == 0:
            return None
        top, bottom = 3*x*x + 2*x - 2, 2*y + 1
    else:
        top, bottom = v - y, u - x
    slope = top * pow(bottom, -1, modulus) % modulus if modulus else top / bottom
    x3 = slope*slope - 1 - x - u
    y3 = slope*(x - x3) - y - 1
    return (x3 % modulus, y3 % modulus) if modulus else (x3, y3)


def multiple(P, n, modulus=None):
    result = None
    while n:
        if n % 2:
            result = point_add(result, P, modulus)
        n //= 2
        if n:
            P = point_add(P, P, modulus)
    return result


def denominators(row):
    """Evaluate the four-denominator height directly in Q, using a translated divisor."""
    q, r, g = key(row)
    root = pow(g, (r-1)//q, r)
    logs = {pow(root, i, r): i for i in range(q)}
    for i, X in enumerate(POINTS):
        for j, R in enumerate(POINTS):
            B = multiple(R, row["multiples"][j])
            for k in range(3, 15):
                Z = point_add(multiple(POINTS[0], k), POINTS[1])
                ZX = point_add(Z, X)
                four = (ZX, point_add(Z, B), Z, point_add(ZX, B))
                if None in four:
                    continue
                d = [isqrt(T[0].denominator) for T in four]
                assert all(n*n == T[0].denominator for T, n in zip(four, d))
                if any(n % r == 0 for n in d):
                    continue
                ratio = d[0]*d[1]*pow(d[2]*d[3], -1, r) % r
                assert logs[pow(ratio, (r-1)//q, r)] == row["height_matrix"][i][j]
                break
            else:
                raise ValueError("Could not find a disjoint translate")


def valuation(n, q):
    assert n
    v = 0
    while n % q == 0:
        n //= q
        v += 1
    return v


def character_valuation(bins):
    """Compute exactly in the uniformizer power basis; return None for a proved zero."""
    q = len(bins)
    # Substitute zeta=1+pi in the inverse-ray polynomial.
    coeff = [sum(bins[j]*comb((-j) % q, k) for j in range(q)) for k in range(q)]
    top = coeff.pop()
    # Phi_q(1+pi)=sum_{i=0}^{q-1} binom(q,i+1)pi^i.
    reduced = [a-top*comb(q, i+1) for i, a in enumerate(coeff)]
    vals = [(q-1)*valuation(a, q)+i for i, a in enumerate(reduced) if a]
    return min(vals, default=None)


def character_norm(bins):
    """Determinant of multiplication in the integral basis 1,zeta,...,zeta^(q-2)."""
    q = len(bins)
    columns = []
    for i in range(q-1):
        coeff = [bins[(i-k) % q] for k in range(q)]
        columns.append([Fraction(a-coeff[-1]) for a in coeff[:-1]])
    matrix = list(map(list, zip(*columns)))
    result = Fraction(1)
    for j in range(q-1):
        pivot = next((i for i in range(j, q-1) if matrix[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            matrix[pivot], matrix[j] = matrix[j], matrix[pivot]
            result = -result
        base = matrix[j]
        result *= base[j]
        for i in range(j+1, q-1):
            factor = matrix[i][j] / base[j]
            matrix[i] = [a-factor*b for a, b in zip(matrix[i], base)]
    assert result.denominator == 1
    return result.numerator


def main():
    local = {key(row): row for row in map(json.loads, (HERE/"local_arithmetic.jsonl").read_text().splitlines())}
    historical = pinned("regulator_receipt") + pinned("character_witness")
    control = (5, 6104201, 3)
    assert len(historical) == 16 and set(local) == set(map(key, historical)) | {control}
    for ref in pinned("kummer_receipt"):
        q, r, g = key(ref)
        assert ref["weil_log"] == local[q, r, g]["weil_log"]
        for column, field in zip(ref["kummer_columns"], ("uP", "uQ")):
            A, B = (multiple(ref[T], n, r) for T,n in zip(("T1","T2"),column))
            U = point_add(A, B, r)
            assert (list(U) if U else [0]) == local[q, r, g][field]
    rows = json.loads((HERE/"analytic_receipt.json").read_text())["rows"]
    analytic = {key(row): row for row in rows}
    assert len(analytic) == len(rows)
    tested = []
    for ref in historical:
        q, r, g = key(ref)
        data = local[q, r, g]
        assert data["eligible"] == ((r-1) % (q*q) == 0)
        assert data["q_splits_in_F"] == (pow(q, (r-1)//q, r) == 1)
        assert data["389_splits_in_F"] == (pow(389, (r-1)//q, r) == 1)
        assert data["disc"] == ref["corrected_discriminant"]
        for name in ("height_matrix", "group", "a_r"):
            if name in ref:
                assert ref[name] == data[name]
        if ref.get("control") or ref.get("global_denominator_witness"):
            denominators(data)
        if "bins" not in ref:
            continue
        assert data["eligible"]
        fresh = analytic[q, r, g]
        bins = fresh["bins"]
        assert len(bins) == q and bins == ref["bins"] and sum(bins) == 0
        assert sum(b*((-j) % q) for j,b in enumerate(bins)) % q == 0
        h = sum(b*comb((-j) % q, 2) for j,b in enumerate(bins)) % q
        assert h == ref["h"] == fresh["h"] == (-2*data["disc"]) % q
        v, norm = character_valuation(bins), character_norm(bins)
        assert v == (valuation(norm, q) if norm else None)
        if "pi_valuation" in ref:
            assert v == ref["pi_valuation"] and norm == ref["norm_of_character_value"]
            assert data["q_splits_in_F"] and data["389_splits_in_F"]
            assert [pow(x,q,r) for x in ref["fifth_roots_of_5_and_389"]] == [q,389]
        tested.append((q,r,g,data["weil_log"],data["disc"],h,v))
    assert len(tested) == 14
    print("q r g w disc h v_pi")
    for result in sorted(tested):
        print(*result)
    q, r, g = control
    extra, sample = local[control], analytic[control]
    assert extra["eligible"] and extra["q_splits_in_F"] and extra["389_splits_in_F"]
    # For B=(F-I)/q, trace(B)=(a_r-2)/q and det(B)=#E(F_r)/q^2.
    assert (extra["a_r"]-2) % (q*q) == 0
    assert (r+1-extra["a_r"]) % q**3 == (q-1)*q*q
    assert extra["disc"] and sample["h"] == (-2*extra["disc"]) % q
    v = character_valuation(sample["bins"])
    norm = character_norm(sample["bins"])
    assert norm == 3654138096400 and valuation(norm, q) == v == 2
    print("Additional prescribed-matrix control:", *control, extra["weil_log"], extra["disc"], sample["h"], v)
    print("All 14 historical analytic rows, 16 historical arithmetic rows and 12 rational height entries agree.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
