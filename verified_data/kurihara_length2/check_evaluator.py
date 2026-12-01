"""Receipts for two checks first run inline (Claude, 2026-12-01):
 (1) the numba Manin evaluator vs the 4,000 PARI mseval controls in manin_table.txt (coprime a/n only);
 (2) the eligible-r search recovers known witnesses r=38711 (q=7) and r=354132545293 (q=107).
usage: python check_evaluator.py GP  -> evaluator_check.json"""
import json, os, sys
from math import gcd
import numpy as np
import mslib, rsearch

HERE = os.path.dirname(os.path.abspath(__file__))
phi, inv = mslib.load_table(), mslib.inverse_table()
rows = [l.split()[1:] for l in open(os.path.join(HERE, "manin_table.txt")) if l.startswith("CTRL")]
cop = [(int(a), int(n), int(v)) for a, n, v in rows if gcd(int(a), int(n)) == 1]
A = np.array([x[0] for x in cop], dtype=np.int64); Nn = np.array([x[1] for x in cop], dtype=np.int64)
exact = mslib.msym_many(A, Nn, phi, inv)
flt = [int(mslib.msym_f(int(a), int(n), phi, inv)) for a, n, _ in cop]
res = dict(controls=len(rows), coprime=len(cop), agree_exact=int(sum(int(e) == v for e, (_, _, v) in zip(exact, cop))),
           agree_float=int(sum(f == v for f, (_, _, v) in zip(flt, cop))), nonzero=int(sum(v != 0 for *_, v in cop)),
           max_denominator=int(max(Nn)))
res["rsearch_q7"] = rsearch.run_block(sys.argv[1], 7, 0, 1000)
res["rsearch_q107"] = rsearch.run_block(sys.argv[1], 107, 15400000, 15500000)
print(json.dumps({k: v for k, v in res.items() if not k.startswith("rsearch")}),
      res["rsearch_q7"]["hits"], res["rsearch_q107"]["hits"])
json.dump(res, open(os.path.join(HERE, "evaluator_check.json"), "w"), indent=1)
