"""Length-four Kurihara digit on 53295337.a1 at q = 3 with an independent evaluator over Codex's cochain table
(Claude, 2026-12-01). The table is read as data (SHA-256 checked against the Codex receipt); the summation,
continued fractions, inverse table and log tables are new code (primelevel.py).
Steps: (1) calibrate index convention and sign on the four archived prime-conductor controls; (2) the four
quartets with conductor <= 641173; (3) lower-length controls at the divisors of 641173.
usage: python length4_check.py TABLE_PATH"""
import hashlib, itertools, json, os, sys, time
import numpy as np
import primelevel as pl

HERE = os.path.dirname(os.path.abspath(__file__))
N = 53295337
path = sys.argv[1]
h = hashlib.sha256()
with open(path, "rb") as f:
    for blk in iter(lambda: f.read(1 << 24), b""):
        h.update(blk)
phi = np.fromfile(path, dtype=np.int8).astype(np.int64)
assert phi.shape[0] == N
t0 = time.time()
inv = pl.inverse_table(N)
out = dict(table_sha256=h.hexdigest(), expected_sha256="942ffc39b36faa34d83adc684d31aedbc14f2ea3cb5666de56f17bfdf793beb4",
           inverse_table_seconds=round(time.time() - t0, 1))
CTRL = [(811, 3, [126, -63, -63]), (2377, 5, [-6, 3, 3]), (2521, 17, [42, -21, -21]), (2593, 7, [-42, 21, 21])]
cal = []
for mode in (0, 1):
    res = []
    for r, g, want in CTRL:
        B = [int(x) for x in pl.bins([r], [g], 3, phi, N, inv, mode, 64)]
        half = [x // 2 for x in B]
        res.append(dict(r=r, bins_all_units=B, all_even=all(x % 2 == 0 for x in B), half=half, want=want,
                        plus=half == want, minus=[-x for x in half] == want))
    cal.append(dict(mode=mode, rows=res, all_plus=all(x["plus"] for x in res), all_minus=all(x["minus"] for x in res)))
    print("mode", mode, [(x["r"], x["half"], x["plus"], x["minus"]) for x in res], flush=True)
out["calibration"] = cal
good = [(c["mode"], 1 if c["all_plus"] else -1) for c in cal if c["all_plus"] or c["all_minus"]]
assert len(good) >= 1, "no convention reproduces the archived controls"
out["conventions_matching_controls"] = good  # the table holds paired values 2 Re F / Omega: halve all-unit sums

def lpr(p):
    fs = [f for f in range(2, p) if (p - 1) % f == 0 and all(f % e for e in range(2, f))]
    g = 2
    while any(pow(g, (p - 1) // f, p) == 1 for f in fs):
        g += 1
    return g

quartets = [(13, 19, 31, 37), (13, 19, 31, 43), (13, 19, 37, 43), (13, 31, 37, 43)]
rows = []
for mode, sign in good:
  for Q in quartets:
    gens = [lpr(l) for l in Q]
    t1 = time.time()
    B2 = pl.bins(list(Q), gens, 3, phi, N, inv, mode, 512)
    assert all(int(x) % 2 == 0 for x in B2)
    B = sign * (B2 // 2)
    D = pl.moment(B, 3, 4)
    rows.append(dict(mode=mode, sign=sign, primes=Q, conductor=int(np.prod(Q)), gens=gens, D=D, digit=D % 3,
                     sum_bins=int(B.sum()), seconds=round(time.time() - t1, 2)))
    print(rows[-1], flush=True)
mode, sign = good[0]
out["quartets"] = rows
low = []
target = (13, 31, 37, 43)
for k in (1, 2, 3):
    for sub in itertools.combinations(target, k):
        gens = [lpr(l) for l in sub]
        B = sign * (pl.bins(list(sub), gens, 3, phi, N, inv, mode, 64) // 2)
        D = pl.moment(B, 3, k)
        low.append(dict(primes=sub, D=D, digit=D % 3))
out["lower_length_controls_at_641173"] = low
print("lower-length digits:", [x["digit"] for x in low], flush=True)
json.dump(out, open(os.path.join(HERE, "length4_check.json"), "w"), indent=1, default=int)
