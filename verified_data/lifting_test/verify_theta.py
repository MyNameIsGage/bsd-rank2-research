"""Exact even modular-symbol moments on the three eligible ray conductors."""

import json
from math import comb
from pathlib import Path


TABLE = Path(__file__).resolve().parents[1] / "prime16231" / "manin_table.json"
CASES = [(7, 38711, 7), (11, 2678941, 2), (13, 6016063, 3)]


def ray_moments(q, r, generator, manin, inverses):
    """Sum the plus symbol from infinity to a/r in each log_g(a) mod q."""
    sums = [0] * q
    a = 1
    for i in range(r - 1):
        # Continued-fraction Manin path, as in prime16231/build_rows.py.
        x, y = a, r
        older, previous, sign = 1, 0, 1
        symbol = 0
        while y:
            quotient, remainder = divmod(x, y)
            current = quotient * previous + older
            c = sign * previous % 389
            row = current * inverses[c] % 389 if c else 389
            symbol += manin[row]
            older, previous, sign = previous, current, -sign
            x, y = y, remainder
        sums[i % q] += symbol
        a = (a * generator) % r
        if a == 1 and i != r - 2:
            raise ValueError("Ray generator has smaller order than declared")
    if a != 1 or (r - 1) % (q * q):
        raise ValueError("Invalid conductor or generator")
    return sums, [sum(comb(j, k)*s for j, s in enumerate(sums)) % q for k in (0, 1, 2)]


if __name__ == "__main__":
    table = json.loads(TABLE.read_bytes())
    if (table["model"] != [0, 1, 1, -2, 0] or table["level"] != 389
            or not table["plus_component_period"] or table["common_denominator"] != 1):
        raise ValueError("Unexpected period or model in symbol table")
    inverses = [0] + [pow(x, -1, 389) for x in range(1, 389)]
    for q, r, generator in CASES:
        bins, moments = ray_moments(q, r, generator, table["numerators"], inverses)
        if moments[:2] != [0, 0]:
            raise ValueError("Unexpected constant or linear moment")
        print(f"q={q} r={r} g={generator} plus_bins={bins} moments={moments}", flush=True)
