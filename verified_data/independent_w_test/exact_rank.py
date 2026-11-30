"""Exact uniqueness of the plus eigen-functional (replaces the floating eigen-gap).

Let A be the integer constraint matrix of manin_algebraic.py (2-term, 3-term, star, and
T_p - a_p for the Hecke primes).  If rank_{F_p}(A^T A) = n - 1 for a prime p, then
rank_Q(A) >= rank_Q(A^T A) >= rank_{F_p}(A^T A) = n - 1, so the rational solution space of
A x = 0 has dimension <= 1.  The rounded table (doubled, integral) satisfies A x = 0 exactly
(checked here again in integers), so the solution space is exactly the line through it.
Usage: python exact_rank.py TABLE.json a1 a2 a3 a4 a6 --gp GP
"""
import sys, json, argparse
import numpy as np
from manin_algebraic import P1, merel, gp_data

PR = 2147483647  # 2^31 - 1


def rank_mod_p(M, p):
    M = M.copy() % p
    n_rows, n_cols = M.shape
    rank = 0
    for col in range(n_cols):
        piv = None
        nz = np.nonzero(M[rank:, col])[0]
        if nz.size == 0:
            continue
        piv = rank + nz[0]
        if piv != rank:
            M[[rank, piv]] = M[[piv, rank]]
        inv = pow(int(M[rank, col]), -1, p)
        M[rank] = (M[rank] * inv) % p
        below = np.nonzero(M[rank + 1:, col])[0] + rank + 1
        if below.size:
            f = M[below, col].reshape(-1, 1)
            M[below] = (M[below] - (f * M[rank]) % p) % p
        rank += 1
        if rank == n_rows:
            break
    return rank


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table")
    ap.add_argument("ainv", nargs=5, type=int)
    ap.add_argument("--gp", required=True)
    a = ap.parse_args()
    d = json.load(open(a.table))
    N = d["N"]; hecke = d["hecke_used"]
    P = P1(N); n = P.size
    an, N2, _ = gp_data(a.gp, str(list(a.ainv)), max(hecke) + 1, [])
    assert N2 == N
    ap_ = {p: an[p - 1] for p in hecke}
    reps = [P.rep(k) for k in range(n)]
    rows = []
    for k, (c, dd) in enumerate(reps):
        r2 = {}; r2[k] = r2.get(k, 0) + 1; j = P.idx(dd, -c); r2[j] = r2.get(j, 0) + 1; rows.append(r2)
        r3 = {}
        for j in (k, P.idx(dd, -c - dd), P.idx(-c - dd, c)):
            r3[j] = r3.get(j, 0) + 1
        rows.append(r3)
        j = P.idx(-c, dd)
        if j != k:
            rows.append({k: 1, j: -1})
    X = {p: merel(p) for p in hecke}
    for p in hecke:
        for k, (c, dd) in enumerate(reps):
            r = {k: -ap_[p]}
            for (m0, m1, m2, m3) in X[p]:
                j = P.idx(c * m0 + dd * m2, c * m1 + dd * m3)
                r[j] = r.get(j, 0) + 1
            rows.append(r)
    # exact integer check of A x = 0 for the doubled table
    x = [int(round(2 * v)) for v in d["table"]]
    viol = sum(1 for r in rows if sum(v * x[j] for j, v in r.items()) != 0)
    # A^T A mod p, built exactly in Python integers then reduced
    AtA = np.zeros((n, n), dtype=np.int64)
    for r in rows:
        ks = list(r.keys()); vs = [r[k] for k in ks]
        for i1, k1 in enumerate(ks):
            for i2, k2 in enumerate(ks):
                AtA[k1, k2] = (AtA[k1, k2] + vs[i1] * vs[i2]) % PR
    rk = rank_mod_p(AtA, PR)
    res = {"table": a.table, "N": N, "n_symbols": n, "constraint_rows": len(rows),
           "integer_violations_of_A_x_eq_0": viol, "prime": PR, "rank_AtA_mod_p": rk,
           "nullity_bound_over_Q": n - rk,
           "conclusion": "solution space over Q is exactly the line through the table" if (rk == n - 1 and viol == 0 and any(x)) else "NOT established"}
    print(json.dumps(res, indent=1))
    json.dump(res, open(a.table.replace(".json", "_exact_rank.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
