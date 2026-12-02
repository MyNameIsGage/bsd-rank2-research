"""Compare the C sweep (sweep.json) with the independent GP mseval bins (gp_runs/) and
the height-side predictions (padic_bsd_predict.log); writes summary.json.

Bins are compared exactly: sha256 of the JSON list of all p bin sums (and the full list
where sweep.json stores it, p <= 3000)."""
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
sweep = json.loads((HERE / "sweep.json").read_text())
bsd = {}
for line in (HERE / "padic_bsd_predict.log").read_text().splitlines():
    m = re.match(r"p=(\d+) pred_c2plus_conn=(\d+) v\(cp\)=(-?\d+) pred_c2minus_conn=(\d+) v\(cm\)=(-?\d+)", line)
    if m:
        bsd[int(m[1])] = dict(c2p=int(m[2]), vp=int(m[3]), c2m=int(m[4]), vm=int(m[5]))
l2 = {}
for line in (HERE / "layer2_probe.log").read_text().splitlines():
    if line.startswith("{"):
        r = json.loads(line)
        l2[r["p"]] = r["c2_minus_connected"]
rows = []
for r in sweep["results"]:
    p = r["p"]
    row = {"p": p, "c2_plus_connected": r["c2_plus_connected"], "c2_plus_full": r["c2_plus_full"],
           "unit": r["c2_plus_unit"], "S0": r["S0"], "S1_mod_p": r["S1_mod_p"],
           "mseval_spotcheck": r["checks"].get("c_symbol_vs_mseval")}
    g = HERE / "gp_runs" / f"gp_bins_{p}.txt"
    if g.exists():
        gb = json.loads(g.read_text().strip().replace(" ", ""))
        row["gp_bins_match"] = hashlib.sha256(json.dumps(gb).encode()).hexdigest() == r["hist_sha256"]
        if r["hist"] is not None:
            assert (gb == r["hist"]) == row["gp_bins_match"]
    else:
        row["gp_bins_match"] = None
    if p in bsd:
        row["height_pred_c2_plus"] = bsd[p]["c2p"]
        row["height_pred_matches"] = bsd[p]["c2p"] == r["c2_plus_connected"] and bsd[p]["vp"] == 0
        row["height_pred_c2_minus"] = bsd[p]["c2m"]
    if p in l2:
        row["layer2_c2_minus"] = l2[p]
        row["layer2_matches_height_pred"] = p in bsd and l2[p] == bsd[p]["c2m"]
    rows.append(row)
    print(row)
(HERE / "summary.json").write_text(json.dumps(rows, indent=1) + "\n", encoding="utf8")
