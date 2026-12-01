"""Independent test of Codex's formula D_n/2 = b_l b_m det(v_l, v_m)^2 (mod q) on all 140 length-two pairs of
verified_data/kurihara_length2/kurihara_pairs.json (Claude, 2026-12-01). The local weights come from
local_weights.gp (own code: PARI elltatepairing / elllog). No parameter is fitted. Writes det_formula_check.json.
usage: python det_formula_check.py GP"""
import json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
GP = sys.argv[1]
d = json.load(open(os.path.join(HERE, "..", "kurihara_length2", "kurihara_pairs.json")))
pairs, L = [], set()
for run in d["runs"]:
    q = run["q"]
    for r in run["scan"] + run["extra"]:
        pairs.append((q, r["l1"], r["l2"], r["D"]))
        L.add((q, r["l1"])); L.add((q, r["l2"]))
for a in d.get("anchors", []):
    pairs.append((a["q"], a["l1"], a["l2"], a["D"])); L.add((a["q"], a["l1"])); L.add((a["q"], a["l2"]))
prog = "L=" + json.dumps(sorted(L)) + ";\n" + open(os.path.join(HERE, "local_weights.gp")).read() + "\nquit\n"
out = subprocess.run([GP, "-q", "-s", "512M"], input=prog, text=True, capture_output=True, check=True).stdout
W = {}
for line in out.splitlines():
    if line.startswith("W "):
        v = line[2:].strip()[1:-1].split(",")
        if len(v) == 3:
            W[(int(v[0]), int(v[1]))] = None
        else:
            W[(int(v[0]), int(v[1]))] = tuple(int(x) for x in v[2:6])
rows, ok, skipped = [], 0, 0
for q, l1, l2, D in pairs:
    a, b = W[(q, l1)], W[(q, l2)]
    if a is None or b is None:
        rows.append(dict(q=q, l1=l1, l2=l2, D=D, skipped="2-dim fixed space")); skipped += 1; continue
    det = (a[0] * b[1] - a[1] * b[0]) % q
    pred = a[2] * b[2] * det * det % q
    obs = D * pow(2, -1, q) % q
    m = pred == obs
    ok += m
    rows.append(dict(q=q, l1=l1, l2=l2, D=D, full_period=obs, b1=a[2], b2=b[2], det=det, prediction=pred, match=m))
res = dict(pairs=len(pairs), tested=len(pairs) - skipped, matched=ok, skipped_two_dim=skipped,
           zeros_observed=sum(1 for r in rows if r.get("full_period") == 0),
           tate_output_already_reduced=sorted({v[3] for v in W.values() if v}), rows=rows)
print({k: v for k, v in res.items() if k != "rows"})
for r in rows:
    if not r.get("match", True) or "skipped" in r:
        print(r)
json.dump(res, open(os.path.join(HERE, "det_formula_check.json"), "w"), indent=1)
