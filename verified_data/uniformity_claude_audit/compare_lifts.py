"""Compare this directory's recomputed 389a1 rows with the project's published table
../uniformity_lemma/combinations/lifts.csv (read as DATA only, after our rows existed).
Fields compared: r, g, w (up to sign; w^2 for Tate-only rows), H, and the row statistics claimed in the deep-dive."""
import csv, json, math, os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
proj = list(csv.DictReader(open(os.path.join(HERE, "..", "uniformity_lemma", "combinations", "lifts.csv"))))
out = {}
for q, name in ((5, "audit_389a1_q5_rows.csv"), (7, "audit_389a1_q7_rows.csv"), (17, "audit_389a1_q17_rows.csv"), (19, "audit_389a1_q19_rows.csv"), (23, "audit_389a1_q23_rows.csv")):
    mine = {int(r["r"]): r for r in csv.DictReader(open(os.path.join(HERE, name)))}
    theirs = {int(r["r"]): r for r in proj if int(r["q"]) == q}
    common = sorted(set(mine) & set(theirs))
    mism = []
    for r in common:
        a, b = mine[r], theirs[r]
        if int(a["w"]) >= 0:
            wok = int(a["w"]) in (int(b["w"]) % q, (-int(b["w"])) % q)
        else:  # Tate-only rows: compare w^2
            wok = int(a["w2_tate"]) == (int(b["w"]) ** 2) % q
        same = int(a["g"]) == int(b["g"]) and Fraction(a["H"]) == Fraction(b["H"]) and wok
        if not same:
            mism.append(r)
    ind = [Fraction(mine[r]["H"]) for r in mine if mine[r]["independent"] == "1"]
    out[q] = dict(mine=len(mine), project=len(theirs), only_mine=sorted(set(mine) - set(theirs)),
                  only_project=sorted(set(theirs) - set(mine)), compared=len(common), mismatches=mism,
                  independent=len(ind), min_abs_H=int(min(abs(h) for h in ind)),
                  gcd_H=math.gcd(*[int(h) for h in ind]))
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "compare_lifts.json"), "w"), indent=1)
