"""POST-HOC output comparison, run only after q7_389a1_part1.csv had been computed.
Reads the project's published data table verified_data/uniformity_lemma/combinations/lifts.csv
(data only; no project code is imported or run) and compares, for q = 7, the set of eligible r,
the generator g, the integer lift H and w.  It was not an input to any computation here and
was not used as a calibration.
"""
import csv, os
HERE = os.path.dirname(os.path.abspath(__file__))
proj_path = os.path.join(HERE, "..", "uniformity_lemma", "combinations", "lifts.csv")
rows = list(csv.DictReader(open(proj_path, encoding="utf-8-sig")))
proj = {int(d["r"]): d for d in rows if d["q"] == "7"}
mine = {int(d["r"]): d for d in csv.DictReader(open(os.path.join(HERE, "q7_389a1_part1.csv")))}
print("project q=7 rows:", len(proj), " independent run rows:", len(mine), " same r set:", set(proj) == set(mine))
diff = []
for r in sorted(set(proj) | set(mine)):
    p, m = proj.get(r), mine.get(r)
    if not p or not m:
        diff.append((r, "missing", bool(p), bool(m))); continue
    if (int(p["g"]), int(p["H"]), int(p["w"])) != (int(m["g"]), int(m["H"]), int(m["w"])):
        diff.append((r, p["g"], m["g"], p["H"], m["H"], p["w"], m["w"]))
print("rows differing in g, integer H or w:", diff)
print("identical rows:", len(proj) - len(diff))
