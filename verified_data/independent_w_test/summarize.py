"""Summaries for the report: counts, anomalies, cross-check tallies.  Writes summary.json."""
import csv, json, os, hashlib, collections

H = os.path.dirname(os.path.abspath(__file__))
def rd(f):
    p = os.path.join(H, f)
    return list(csv.DictReader(open(p))) if os.path.exists(p) else []

def stats(rows, q, target):
    c = collections.Counter()
    anomalies = []
    for d in rows:
        w, h, ind = int(d["w"]), int(d["h"]), int(d["independent_by_group_dlog"])
        if w == 0:
            c["dependent"] += 1
            if h != 0 or ind != 0: anomalies.append(d)
        else:
            c["independent"] += 1
            ratio = int(d["ratio"])
            c[f"ratio_{ratio}"] += 1
            if ratio != target or ind != 1: anomalies.append(d)
        if int(d["sum_bins"]) != 0: anomalies.append(d)
    return dict(c), [{k: d[k] for k in ("r", "g", "w", "H", "h", "ratio", "independent_by_group_dlog")} for d in anomalies]

out = {}
requested = [38711, 1375921, 1655123, 1692167, 1929523, 1947653, 2015371, 2413153, 2724401,
             3155993, 3316517, 3348563, 3414713, 3673727, 3825529]
p1 = rd("q7_389a1_part1.csv")
byr = {int(d["r"]): d for d in p1}
out["requested_15"] = [{k: byr[r][k] for k in ("r", "g", "w", "H", "h", "ratio", "independent_by_group_dlog")} for r in requested]
out["eligible_below_4e6_not_in_request"] = sorted(r for r in byr if r < 4_000_000 and r not in requested)
out["part1_stats"] = stats(p1, 7, 5)
ext = rd("q7_389a1_extension.csv")
elig = json.load(open(os.path.join(H, "q7_389a1_extension.csv.eligible.json")))["eligible"] if os.path.exists(os.path.join(H, "q7_389a1_extension.csv.eligible.json")) else []
ext_r = [int(d["r"]) for d in ext]
out["extension_rows"] = len(ext_r)
out["extension_unique"] = len(set(ext_r))
out["extension_eligible_listed"] = len(elig)
out["extension_matches_eligible_list"] = sorted(set(ext_r)) == sorted(elig)
out["extension_max_r"] = max(ext_r) if ext_r else None
out["extension_stats"] = stats(ext, 7, 5)
bins = collections.Counter()
for d in ext:
    b = int(d["r"]) // 50_000_000
    bins[(b, "dep" if d["w"] == "0" else "ind")] += 1
out["extension_by_50M"] = {f"{b*50}M-{(b+1)*50}M": {"independent": bins[(b, "ind")], "dependent": bins[(b, "dep")]} for b in range(10)}
c45 = rd("q7_2045.csv")
out["curve2045_stats"] = stats(c45, 7, 4)
out["curve2045_rows"] = sorted(({k: d[k] for k in ("r", "g", "w", "H", "h", "ratio", "independent_by_group_dlog")} for d in c45), key=lambda d: int(d["r"]))
# cross-checks
def tally(f, col):
    rows = rd(f)
    return {"rows": len(rows), "agree": sum(int(d[col]) for d in rows)} if rows else None
out["w2_second_method"] = {f: tally(f, "w2_equal") for f in ("wcheck_own_389_part1.csv", "wcheck_own_2045.csv", "wcheck_own_389_extension.csv")}
out["eligibility_own"] = {f: tally(f, "eligible_own") for f in ("wcheck_own_389_part1.csv", "wcheck_own_2045.csv", "wcheck_own_389_extension.csv")}
def htally(f):
    rows = rd(f)
    return {"rows": len(rows), "H_equal": sum(int(d["H_equal"]) for d in rows), "bins_equal": sum(int(d["bins_equal"]) for d in rows),
            "r": [int(d["r"]) for d in rows], "max_scale_dev": max(float(d["pari_scale_max_dev_from_1"]) for d in rows)} if rows else None
out["h_second_impl"] = {f: htally(f) for f in ("hcheck_pari_389_part1.csv", "hcheck_pari_2045.csv", "hcheck_pari_389_extension.csv")}
own = {f: {int(d["r"]): d for d in rd(f)} for f in ("wcheck_own_389_part1.csv", "wcheck_own_2045.csv", "wcheck_own_389_extension.csv")}
out["g_agree_own_vs_pari"] = {f: sum(1 for d in v.values() if d["g"] == d["g_pari"]) for f, v in own.items()}
out["w_exact_agree_own_vs_pari"] = {f: sum(1 for d in v.values() if d["w_own"] == d["w_pari"]) for f, v in own.items()}
out["prediction_sha256"] = hashlib.sha256(open(os.path.join(H, "PREDICTION.txt"), "rb").read()).hexdigest()
json.dump(out, open(os.path.join(H, "summary.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k not in ("curve2045_rows", "requested_15")}, indent=1))
