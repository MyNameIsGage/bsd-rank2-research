"""Fast audit of packet weights, totals and hashes. No third-party imports."""
import argparse
import ast
import csv
from hashlib import sha256
from itertools import permutations
import json
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOCAL = ("README.md hypotheses.md plan.md manin.py fast.c run.py verify.py arithmetic.gp "
         "arithmetic.txt certificate.json parents.csv rounding.csv").split()
BASE = ("audit.py symbols.py kernel.c symbols.csv regulator_saturation.py regulator_saturation.csv "
        "regulator.csv audit.json proof.md symbols.md").split()


def check(condition, where):
    if not condition:
        raise ValueError(where)


def manifest():
    lines = []
    for name in sorted(LOCAL+["../"+n for n in BASE]):
        data = (HERE/name).read_bytes().replace(b"\r\n", b"\n")
        lines.append(f"{sha256(data).hexdigest()}  {name}\n")
    return "".join(lines)


def determinant(G):
    total = 0
    for perm in permutations(range(4)):
        term = 1
        for i, j in enumerate(perm):
            term *= G[i][j]*(-1)**sum(a > j for a in perm[:i])
        total += term
    return total


def reweight():
    doc = json.loads((HERE/"certificate.json").read_text(encoding="ascii"))
    coeff, arith = doc["coefficient"], doc["arithmetic"]
    p, m, a = 157, 157**2, coeff["alpha_mod_p2"]
    check(doc["modulus"] == m and doc["gamma"] == p+1 and coeff["p"] == p, "conventions")
    check(a%p == 9 and (a*a-9*a+p)%m == 0, "alpha")
    v, half = pow(a, -1, m), pow(2, -1, m)
    expected = [b for b in range(1, (m+1)//2) if b%p]
    C = D = 0
    M = [0]*5
    with (HERE/"parents.csv").open(encoding="ascii") as f:
        for n, row in zip(expected, list(csv.reader(f))[1:], strict=True):
            b, y, s2, s1, S, c, l, raw, direct, *x = map(int, row)
            check(b == n and 0 <= y < m and 0 <= S < p, n)
            check(pow(b, p-1, p*m) == pow(p+1, (p-1)*y, p*m), ("log", b))
            mass = (v**2*s2-v**3*s1) % m
            beta = p*(v**3*pow(b, -1, p)*S % p)
            # The increment by beta has square zero. This recovers F' times
            # beta without evaluating any derivative or raw Stirling weights.
            def contribution(f):
                return (f(y)*(mass-1)+f(y+beta)) % m
            check(x == [contribution(lambda t: t**k) for k in range(5)], ("raw", b))
            check(c == comb(y, 4)*mass*half % m, ("constant", b))
            check((c+l)%m == raw == direct == contribution(lambda t: comb(t, 4))*half % m,
                  ("binomial", b))
            check(0 <= l < m and l % p == 0, ("correction", b))
            C += 2*c
            D += 2*l
            M = [(u+2*w)%m for u, w in zip(M, x)]
    check(len(expected) == coeff["pairs"] and 2*len(expected) == coeff["parents"], "coverage")
    check(M == coeff["M_mod_p2"] and not any(M[:4]), "moments")
    check(C%m == coeff["constant"] and D%m == coeff["correction"], "paired totals")
    c4 = (C+D)%m
    check(c4 == coeff["paired"] == coeff["raw"] == coeff["direct"] == M[4]*pow(48, -1, m)%m,
          "c4")
    lines = (HERE/"arithmetic.txt").read_text(encoding="ascii").splitlines()
    matrix = next(s for s in lines if s.startswith("normalized Gram")).split(" = ")[1]
    G = ast.literal_eval("["+matrix.replace("; ", "], [")+"]")
    R, eps = determinant(G)%m, (1-v)**2%m
    product = 2*eps*R%m
    check(R == arith["R_gamma_mod_p2"] and eps == arith["epsilon_mod_p2"], "arithmetic")
    check(c4 == product == arith["product_mod_p2"] and c4%p == 0 and c4 != 0, "valuation")
    check((c4//p)*pow(product//p, -1, p)%p == arith["ratio_mod_p"] == 1, "unit")
    print(len(expected), "pairs, M =", M, "c4 =", c4, "R_gamma =", R, "product =", product)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-hashes", action="store_true")
    args = parser.parse_args()
    reweight()
    path = HERE/"SHA256SUMS"
    if args.write_hashes:
        path.write_text(manifest(), encoding="ascii", newline="\n")
    check(path.read_text(encoding="ascii") == manifest(), "SHA256SUMS")
    print("All", len(LOCAL)+len(BASE), "SHA-256 digests match.")
