"""Exact finite modular-symbol sum for the split prime of 389a1, Python 3."""

import hashlib
import json
import math
import platform
from fractions import Fraction
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    table_path = Path(__file__).with_name("manin_table.json")
    raw_table = table_path.read_bytes()
    record = json.loads(raw_table)
    p = 389
    modulus = p * p
    denominator = record["common_denominator"]
    values = record["numerators"]
    check(record["model"] == [0, 1, 1, -2, 0], "wrong curve")
    check(record["level"] == record["discriminant"] == p, "wrong curve invariants")
    check(record["plus_component_period"] is True, "wrong period convention")
    check(len(values) == p + 1 and all(type(x) is int for x in values), "bad table")
    check(denominator == 1, "unexpected denominator")
    inverse = [0] + [pow(i, -1, p) for i in range(1, p)]

    def edge(c, d):
        # A matrix of determinant 1 transports infinity -> 0. Its oriented
        # edge has the stored value indexed by its projective bottom row.
        c %= p
        if c:
            return values[d * inverse[c] % p]
        check(d % p != 0, "nonprimitive edge")
        return values[p]

    def cusp_value(numerator, divisor):
        # Evaluate the oriented path infinity -> numerator/divisor using
        # consecutive continued-fraction convergents. Denominators suffice:
        # their alternating determinant sign adjusts the first column.
        previous, older = 0, 1
        sign, result = 1, 0
        while divisor:
            quotient, remainder = divmod(numerator, divisor)
            current = quotient * previous + older
            result += edge(sign * previous, current)
            previous, older = current, previous
            sign = -sign
            numerator, divisor = divisor, remainder
        return result

    representatives = [(1, t) for t in range(p)] + [(0, 1)]
    for c, d in representatives:
        check(edge(c, d) + edge(d, -c) == 0, "Manin two-term relation")
        check(edge(c, d) + edge(d, -c - d) + edge(-c - d, c) == 0,
              "Manin three-term relation")
    for t in range(1, p):
        check(cusp_value(-1, t) - cusp_value(0, 1) == values[t], "edge orientation")
        check(cusp_value(-1, t) == cusp_value(1, t), "plus eigenspace")

    def hecke_cusp(n, q, ell):
        if q == 0:
            return 0
        result = cusp_value(ell * n, q)
        for i in range(ell):
            result += cusp_value(n + i * q, q * ell)
        return result

    # Weight 2 and level 389 have Sturm bound floor(2*(389+1)/12) = 65.
    sturm_bound = 2 * (p + 1) // 12
    hecke_primes = [n for n in range(2, sturm_bound + 1)
                    if all(n % q for q in range(2, math.isqrt(n) + 1))]
    for ell in hecke_primes:
        points = 1 + sum((y*y + y - x*x*x - x*x + 2*x) % ell == 0
                         for x in range(ell) for y in range(ell))
        trace = ell + 1 - points
        for t in range(p):
            check(hecke_cusp(-1, t, ell) - hecke_cusp(0, 1, ell) == trace*values[t],
                  f"Hecke T_{ell} relation")
        check(hecke_cusp(0, 1, ell) == trace*values[p], f"Hecke T_{ell} at infinity")

    # At conductor p^2, omega(a) = a^p and (1+p)^j = 1+jp modulo p^2.
    # In the split case alpha = 1, so the measure on this class is precisely
    # the plus modular symbol evaluated at its representative divided by p^2.
    moments = [0] * p
    sample_count = 0
    for a in range(1, p):
        omega = pow(a, p, modulus)
        for j in range(p):
            b = (omega + a * p * j) % modulus
            fermat_quotient = (pow(b, p-1, modulus) - 1) // p
            check(b % p == a and (-fermat_quotient) % p == j, "exponent mismatch")
            moments[j] += cusp_value(b, modulus)
            sample_count += 1
    sums = [sum(math.comb(j, k) * moments[j] for j in range(p))
            for k in range(4)]
    # Positive discriminant gives two real components. SW divide their symbol
    # by the full real Néron period; GP uses the identity component.
    sw_values = [Fraction(value, 2 * denominator) for value in sums]
    sw_residues = [(x.numerator * pow(x.denominator, -1, p)) % p for x in sw_values]
    print(f"Python {platform.python_version()}. PARI table origin {record['pari_version']}.")
    print(f"table SHA256 {hashlib.sha256(raw_table).hexdigest()}")
    print(f"Passed Manin S and R relations and all {len(hecke_primes)} prime Hecke operators")
    print(f"through the weight-2 level-{p} Sturm bound {sturm_bound} on all {p+1} edges.")
    print(f"Primitive component-period table, gcd of numerator entries = {math.gcd(*values)}.")
    print(f"Model {record['model']}, p={p}, gamma=1+p, n=2, measure alpha=1.")
    print(f"{sample_count} unit classes from {p-1} Teichmueller lifts and {p} exponents.")
    print(f"PARI component-period P_2 coefficient numerators k=0..3: {sums}; common denominator {denominator}.")
    print(f"Stein-Wuthrich full-period P_2 coefficients k=0..3: {[str(x) for x in sw_values]}.")
    print(f"Stein-Wuthrich L_p(T) residues k=0..3 modulo {p}: {sw_residues}.")
    print("The residue of c3 is nonzero." if sw_residues[3] else "The residue of c3 is zero.")
    check(sample_count == (p-1)*p, "incorrect class count")
    check(sw_residues[3] != 0, "nonvanishing unresolved at this precision")


if __name__ == "__main__":
    main()
