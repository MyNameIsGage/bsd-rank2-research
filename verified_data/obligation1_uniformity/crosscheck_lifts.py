"""Post-hoc cross-check of our clean-room split_prime_results.json against existing lifts.csv."""
import csv
import json
import os

base_dir = os.path.dirname(__file__)
res_path = os.path.join(base_dir, "split_prime_results.json")
lifts_path = os.path.normpath(os.path.join(base_dir, "..", "uniformity_lemma", "combinations", "lifts.csv"))

with open(res_path, encoding="utf-8") as f:
    res = json.load(f)

lifts = {}
with open(lifts_path, encoding="utf-8") as f:
    for row in csv.DictReader(f):
        q = int(row["q"])
        if q in (5, 7, 11, 13):
            lifts.setdefault(q, {})[int(row["r"])] = {
                "g": int(row["g"]),
                "w_sq": int(row["square"]),
                "H": int(row["H"]),
                "h": int(row["h"]),
            }

for q_str, data in res["results"].items():
    q = int(q_str)
    X = data["X"]
    our_q2 = {row["r"]: row for row in data["split_primes"] if row["v_q_r_minus_1"] >= 2}
    ref_in_range = {r: v for r, v in lifts[q].items() if r <= X}
    missing = set(ref_in_range.keys()) - set(our_q2.keys())
    # Note: lifts.csv may stop at a smaller cutoff X_ref < X, so check up to min(X, max(ref))
    max_ref = max(ref_in_range.keys()) if ref_in_range else 0
    extra_below_ref = {r for r in our_q2 if r <= max_ref} - set(ref_in_range.keys())
    w_matches = 0
    g_matches = 0
    for r, ref in ref_in_range.items():
        if r in our_q2:
            if our_q2[r]["g"] == ref["g"]:
                g_matches += 1
            if our_q2[r]["w_sq_mod_q"] == ref["w_sq"]:
                w_matches += 1
    # Also check modular symbol H_r matches where computed
    ms_map = {m["r"]: m for m in data["modular_symbol_checks"] if "H_r" in m}
    H_checked = 0
    H_matches = 0
    for r, ref in ref_in_range.items():
        if r in ms_map:
            H_checked += 1
            if ms_map[r]["H_r"] == ref["H"]:
                H_matches += 1
    print(
        f"q={q:2d}: ref_in_range={len(ref_in_range):2d}, missing={len(missing)}, "
        f"extra<=max_ref={len(extra_below_ref)}, g_match={g_matches}/{len(ref_in_range)}, "
        f"w^2_match={w_matches}/{len(ref_in_range)}, H_r_match={H_matches}/{H_checked}"
    )
    if missing:
        print("  MISSING:", sorted(missing))
    if extra_below_ref:
        print("  EXTRA<=max_ref:", sorted(extra_below_ref))
