"""Spot-check of Codex's 162-quartet table on 53295337.a1 (Claude, 2026-12-01): recompute the signed integer and
digit with primelevel.py over the shared cochain for a fixed random sample of full-rank and deficient quartets,
selected by a seeded RNG before any computation. Also recompute prod b_l from my own Tate weights
(local_53295337.log) where available. Writes spotcheck_quartets.json.
usage: python spotcheck_quartets.py TABLE"""
import json, os, random, sys, time
import numpy as np
import primelevel as pl

HERE = os.path.dirname(os.path.abspath(__file__))
N = 53295337
summ = json.load(open(os.path.join(HERE, "..", "length4_and_sw_extension", "quartets", "summary.json")))
Q = summ["quartets"]
rng = random.Random(20261201)
full = [x for x in Q if x["rank"] == 4]
defi = [x for x in Q if x["rank"] < 4]
sample = rng.sample(full, 8) + rng.sample(defi, 8)
phi = np.fromfile(sys.argv[1], dtype=np.int8).astype(np.int64)
inv = pl.inverse_table(N)

def lpr(p):
    fs = [f for f in range(2, p) if (p - 1) % f == 0 and all(f % e for e in range(2, f))]
    g = 2
    while any(pow(g, (p - 1) // f, p) == 1 for f in fs):
        g += 1
    return g

mine_b = {}
for line in open(os.path.join(HERE, "local_53295337.log")):
    if line.startswith("ROW "):
        v = line[4:].strip()[1:-1].replace("[", "").replace("]", "").split(",")
        mine_b[int(v[0])] = int(v[3])
rows = []
for x in sample:
    P = x["primes"]
    t = time.time()
    B = pl.bins(list(P), [lpr(l) for l in P], 3, phi, N, inv, 0, 512)
    assert all(int(v) % 2 == 0 for v in B)
    D = pl.moment(B // 2, 3, 4)
    tb = None
    if all(l in mine_b for l in P):
        tb = 1
        for l in P:
            tb = tb * mine_b[l] % 3
    rows.append(dict(primes=P, n=x["n"], rank=x["rank"], D_codex=x["mixed_integer"], D_mine=D, digit_codex=x["digit"],
                     digit_mine=D % 3, match=(D == x["mixed_integer"]), tate_product_codex=x["tate_product"], tate_product_mine=tb,
                     seconds=round(time.time() - t, 2)))
    print(rows[-1], flush=True)
res = dict(sample_seed=20261201, sampled_full_rank=8, sampled_deficient=8, matched=sum(r["match"] for r in rows),
           full_rank_nonzero=sum(1 for r in rows if r["rank"] == 4 and r["digit_mine"] != 0),
           deficient_zero=sum(1 for r in rows if r["rank"] < 4 and r["digit_mine"] == 0), rows=rows)
print({k: v for k, v in res.items() if k != "rows"})
json.dump(res, open(os.path.join(HERE, "spotcheck_quartets.json"), "w"), indent=1)
