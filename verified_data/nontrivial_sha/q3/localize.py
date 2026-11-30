"""Localize explicit Schaefer--Stoll elements at two auxiliaries and 50 split primes."""
from collections import Counter
from fractions import Fraction
from itertools import count
from math import isqrt, lcm
from pathlib import Path
import json


HERE = Path(__file__).resolve().parent
MODULUS = [-236639, -4351, 6040, -3379, 1693, -7, 7, -4, 1]
DERIVATIVE = [j * a for j, a in enumerate(MODULUS)][1:]


def evaluate(coefficients, root, modulus):
    result = 0
    for coefficient in reversed(coefficients):
        result = (result * root + coefficient) % modulus
    return result


def integral_form(text):
    coefficients = [Fraction(a.strip()) for a in text.strip("[]").split(",")]
    denominator = lcm(*(a.denominator for a in coefficients))
    return [int(a * denominator) for a in coefficients], denominator


def cube_log(element, root, prime, zeta):
    # Exact image in Q_p^*/Q_p^{*3}. A split simple root specifies a p-adic
    # embedding. Hensel lifting also handles nonunit presentations of elements.
    numerator, denominator = element
    vden = 0
    while denominator % prime == 0:
        denominator //= prime
        vden += 1
    modulus = prime
    while True:
        value = evaluate(numerator, root, modulus)
        if value:
            break
        next_modulus = modulus**2
        root -= evaluate(MODULUS, root, next_modulus) * pow(
            evaluate(DERIVATIVE, root, next_modulus), -1, next_modulus
        )
        root %= next_modulus
        modulus = next_modulus
    vnum = 0
    while value % prime == 0:
        value //= prime
        vnum += 1
    if (vnum - vden) % 3:
        raise ValueError(("ramified Kummer element", prime, root))
    residue = pow(value * pow(denominator, -1, prime) % prime, (prime - 1) // 3, prime)
    return [1, zeta, zeta**2 % prime].index(residue)


def rank(matrix):
    rows = [[a % 3 for a in row] for row in matrix]
    pivots = 0
    for col in range(len(rows[0]) if rows else 0):
        pivot = next((i for i in range(pivots, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[pivots], rows[pivot] = rows[pivot], rows[pivots]
        scale = rows[pivots][col]
        rows[pivots] = [(v * scale) % 3 for v in rows[pivots]]
        for i in range(pivots + 1, len(rows)):
            factor = rows[i][col]
            rows[i] = [(a - factor * b) % 3 for a, b in zip(rows[i], rows[pivots])]
        pivots += 1
    return pivots


def select_columns(rows, columns):
    return [[row[i] for i in columns] for row in rows]


def roots_mod(prime):
    # f(u) is a quartic in s=u(u-1); the other point in the pair is 1-u.
    roots = []
    for u in range(1, (prime + 1) // 2):
        s = u * (u - 1) % prime
        if ((((s + 1) * s + 1689) * s + 4351) * s - 236639) % prime == 0:
            roots.extend([u, (1 - u) % prime])
    return sorted(roots)


def local_record(prime, roots, elements):
    # Points +/-T have complementary u values, and sum of these u values is 1.
    base = [roots[0]]
    if len(roots) == 8:
        base.append(next(u for u in roots if (u + roots[0] - 1) % prime and u != roots[0]))
    zeta = next(i for i in range(2, prime) if (i*i+i+1) % prime == 0)
    rows = [[cube_log(el, u, prime, zeta) for el in elements] for u in base]
    return dict(prime=prime, torsion_roots=roots, basis_roots=base,
                mu3_generator=zeta, all_local_rows=rows)


def primes_one_mod_three():
    for p in count(7, 6):
        if all(p % d for d in range(5, isqrt(p) + 1, 2)):
            yield p


def main():
    # Coefficients of the two rational point images in ascending order, times
    # 40527. verify_local.py instead uses the short-model tangent formula.
    pnum = [1051088,-183904,81096,-54176,280,-336,224,-64]
    qnum = [12722864,-2777632,81096,-54176,280,-336,224,-64]
    elements = [(pnum,40527),(qnum,40527)]
    source = (HERE / "explicit_elements.gp").read_text("ascii").splitlines()
    for i in (1,2):
        line = next(row for row in source if row.startswith(f"A{i}=Mod(Polrev(["))
        elements.append(integral_form(line.split("[",1)[1].split("]",1)[0]))
    aux, sample = [], []
    for p in primes_one_mod_three():
        # 19,79 divide the polynomial index and have PARI group structures
        # [6,2] and [97], hence neither is a split prime.
        if p in (19, 79, 53295337):
            continue
        roots = roots_mod(p)
        if len(roots) == 8:
            sample.append(local_record(p, roots, elements))
        elif len(roots) == 2 and len(aux) < 2:
            record = local_record(p, roots, elements)
            trial = [r["all_local_rows"][0][:2] for r in aux + [record]]
            if rank(trial) > len(aux):
                aux.append(record)
        if len(sample) == 50 and len(aux) == 2:
            break
    allrows = [row for rec in aux + sample for row in rec["all_local_rows"]]
    choices = [2,3]
    cols = [0,1,2,3]
    if rank(allrows) != 4:
        raise ArithmeticError("four claimed Selmer classes failed independence")
    auxrows = [rec["all_local_rows"][0] for rec in aux]
    corrections = []
    for col in choices:
        corrections.append(next([x,y] for x in range(3) for y in range(3)
                                if all((row[col]+x*row[0]+y*row[1]) % 3 == 0 for row in auxrows)))
    for rec in aux + sample:
        rows = rec["all_local_rows"]
        rec["selmer_rows"] = select_columns(rows, cols)
        rec["strict_rows"] = [[(row[col] + c[0]*row[0] + c[1]*row[1]) % 3
                               for col,c in zip(choices, corrections)] for row in rows]
        rec["strict_rank"] = rank(rec["strict_rows"])
    proof_rows = []
    for rec in aux + sample:
        for i,row in enumerate(rec["selmer_rows"]):
            if rank([x[2] for x in proof_rows] + [row]) > len(proof_rows):
                proof_rows.append([rec["prime"], rec["basis_roots"][i], row])
    result = dict(curve="53295337.a1", ainvs=[1,-1,0,94,9], q=3,
                  columns=["P", "Q", *[f"alpha_{c-1}" for c in choices]],
                  correction_coefficients_P_Q=corrections, independent_rows=proof_rows,
                  auxiliary=aux, first_50=sample,
                  observed_rank_counts=sorted(Counter(rec["strict_rank"] for rec in sample).items()))
    (HERE/"localizations.json").write_text(json.dumps(result,indent=2)+"\n", "utf-8")
    print("independent rows", proof_rows, "basis", result["columns"])
    print("aux",[(r["prime"],r["selmer_rows"]) for r in aux], "corrections", corrections)
    print("first/last primes",sample[0]["prime"],sample[-1]["prime"],
          "ranks", result["observed_rank_counts"])


if __name__ == "__main__":
    main()
