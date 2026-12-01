"""Compare every computed Kurihara residue with the 2x2 determinant of the local images of P, Q
(Claude, 2026-12-01). Prediction (Kolyvagin-system heuristic, given Sel_q = <P, Q>):
D_{l1 l2} = 0 mod q  <=>  det [[lam_P(l1), lam_Q(l1)], [lam_P(l2), lam_Q(l2)]] = 0 mod q.
Also tests whether the ratio D/det factors as f(l1) g(l2) (rank-one test on quadruples).
Writes analysis.json."""
import json, os, itertools

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "kurihara_pairs.json")))
lam = {}
for line in open(os.path.join(HERE, "local_images.log")):
    if line.startswith("LAM "):
        v = line[4:].strip()[1:-1].split(",")
        lam[(int(v[0]), int(v[1]))] = (int(v[2]), int(v[3]))
out = {"per_q": [], "anchors_and_totals": {}}
tot = dict(pairs=0, zero=0, agree=0)
for run in d["runs"]:
    q = run["q"]
    rows = {}
    for r in run["scan"] + run["extra"]:
        rows[(r["l1"], r["l2"])] = r
    stats = dict(q=q, pairs=0, zero_D=0, zero_det=0, agree=0, rows=[])
    ratio = {}
    for (l1, l2), r in sorted(rows.items()):
        a, b = lam[(q, l1)], lam[(q, l2)]
        det = (a[0] * b[1] - a[1] * b[0]) % q
        D = r["D_mod_q"]
        ok = (D == 0) == (det == 0)
        stats["pairs"] += 1; stats["zero_D"] += D == 0; stats["zero_det"] += det == 0; stats["agree"] += ok
        if det:
            ratio[(l1, l2)] = D * pow(det, -1, q) % q
        stats["rows"].append(dict(l1=l1, l2=l2, D_mod_q=D, lam1=a, lam2=b, det=det, agree=ok,
                                  ratio=ratio.get((l1, l2)), lin=[r["m_const"], r["m_lin1"], r["m_lin2"]]))
    # rank-one test of the ratio: R(i,j) R(k,l) == R(i,l) R(k,j) whenever all four are defined
    ls = sorted({l for p in ratio for l in p})
    checks = fails = 0
    for i, k in itertools.combinations(ls, 2):
        for j, l in itertools.combinations(ls, 2):
            if not (i < j and i < l and k < j and k < l):
                continue
            ks = [(i, j), (k, l), (i, l), (k, j)]
            if all(x in ratio for x in ks):
                checks += 1
                fails += (ratio[(i, j)] * ratio[(k, l)] - ratio[(i, l)] * ratio[(k, j)]) % q != 0
    stats["rank_one_ratio_test"] = dict(quadruples=checks, failures=fails)
    out["per_q"].append(stats)
    tot["pairs"] += stats["pairs"]; tot["zero"] += stats["zero_D"]; tot["agree"] += stats["agree"]
    print(q, {k: v for k, v in stats.items() if k != "rows"})
out["anchors_and_totals"] = tot
print(tot)
json.dump(out, open(os.path.join(HERE, "analysis.json"), "w"), indent=1)
