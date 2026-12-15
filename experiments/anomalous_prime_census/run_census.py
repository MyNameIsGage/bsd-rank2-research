#!/usr/bin/env python3
"""
Season 2 Experiment 8: Theorem C Anomalous-Prime Census (Ranks 2 & 3).

Converts candidates.json to GP input, runs independent PARI/GP evaluation
(census_eval.gp), classifies every pair into the four Theorem C mechanism buckets,
checks the rank-3 criterion and p=3 behavior, analyzes v_p(kappa) >= 2 drivers,
and emits census_table.csv + census_results.json + census_summary.json.
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_GP = str(
    Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
)


def write_gp_input(candidates: list[dict], out_path: Path) -> None:
    lines = []
    for c in candidates:
        aa = "[" + ",".join(str(x) for x in c["ainvs"]) + "]"
        pts = "[" + ",".join(f"[{p[0]},{p[1]}]" for p in c["gens"]) + "]"
        lines.append(
            f'["{c["label"]}",{c["conductor"]},{c["rank"]},{c["p"]},{c["m"]},'
            f'{c["tam"]},{c["tors"]},{c["sha_an"]},{aa},{pts}]'
        )
    out_path.write_text("\n".join(lines) + "\n", encoding="ascii")


def classify_bucket(v_R: int, local_tor: int) -> str:
    reg_hit = v_R >= -1
    tor_hit = local_tor == 1
    if reg_hit and tor_hit:
        return "both"
    if reg_hit:
        return "pure_regulator"
    if tor_hit:
        return "pure_local_torsion"
    return "neither"


def classify_vK_ge_2_driver(row: dict) -> str:
    if row["v_K"] < 2:
        return "n/a"
    if row["iota"] == 0:
        return "iota_eq_0"
    reg_hit = row["v_R"] >= -1
    tor_hit = row["local_tor"] == 1
    if reg_hit and tor_hit:
        if row["v_R"] >= 0:
            return "both_and_deep_reg"
        return "both_mechanisms"
    if reg_hit and not tor_hit:
        if row["v_R"] >= 0:
            return "pure_reg_vR_ge_0"
        return "unexpected_nonsplit_vR_neg1"
    if tor_hit and not reg_hit:
        return "pure_tor_deep_chi"
    return "unexpected_neither"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gp", default=DEFAULT_GP)
    args = ap.parse_args()

    cand_data = json.loads((HERE / "candidates.json").read_text(encoding="utf-8"))
    candidates = cand_data["candidates"]
    gp_in = HERE / "candidates_gp.txt"
    write_gp_input(candidates, gp_in)

    t0 = time.perf_counter()
    proc = subprocess.run(
        [args.gp, "-q", "-f", "-s", "256M", "census_eval.gp"],
        cwd=str(HERE),
        capture_output=True,
        text=True,
        check=False,
    )
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        print("GP STDERR:\n", proc.stderr)
        print("GP STDOUT tail:\n", "\n".join(proc.stdout.splitlines()[-30:]))
        raise SystemExit(f"GP exited with {proc.returncode}")

    (HERE / "census_eval.log").write_text(proc.stdout, encoding="utf-8")
    if proc.stderr.strip():
        print("GP STDERR:\n", proc.stderr)

    rows = []
    errors = []
    header = None
    for line in proc.stdout.splitlines():
        if line.startswith("HEADER,"):
            header = line.split(",")[1:]
        elif line.startswith("ROW,"):
            parts = line.split(",")[1:]
            rec = dict(zip(header, parts))
            int_fields = [
                "N", "rank", "p", "m", "ap", "tam", "tors", "sha_an",
                "iota", "local_tor", "tor_log_agree", "v_R", "v_K",
                "R_u2", "K_u2", "v_s2", "v_estar", "v_A", "v_w", "v_d",
                "v_w1", "v_A11", "v_fc", "v_chi", "v_err",
                "rank_A_mod_p", "rank_p2G_mod_p", "v_c6",
            ]
            for f in int_fields:
                rec[f] = int(rec[f])
            rec["bucket"] = classify_bucket(rec["v_R"], rec["local_tor"])
            rec["criterion_lhs"] = rec["v_K"] >= 1
            rec["criterion_rhs"] = (rec["v_R"] >= -1) or (rec["local_tor"] == 1)
            rec["criterion_holds"] = rec["criterion_lhs"] == rec["criterion_rhs"]
            rec["vK_ge2_driver"] = classify_vK_ge_2_driver(rec)
            rows.append(rec)
        elif line.startswith("ERROR,"):
            errors.append(line)

    print(f"Evaluated {len(rows)} rows in {elapsed:.2f}s (errors: {len(errors)})")
    for e in errors:
        print("  ", e)

    # Write CSV
    csv_fields = [
        "label", "N", "rank", "p", "m", "ap", "tam", "tors", "sha_an",
        "iota", "local_tor", "tor_log_agree", "v_R", "v_K", "bucket",
        "criterion_holds", "vK_ge2_driver",
        "R_u2", "K_u2", "v_s2", "v_estar", "v_A", "v_w", "v_d",
        "v_w1", "v_A11", "v_fc", "v_chi", "v_err", "smith",
        "rank_A_mod_p", "rank_p2G_mod_p", "v_c6",
    ]
    csv_path = HERE / "census_table.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=csv_fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in csv_fields})

    # Compute rich summary stats
    summary = {
        "total_rows": len(rows),
        "errors": errors,
        "elapsed_sec": round(elapsed, 3),
        "criterion_holds_all": all(r["criterion_holds"] for r in rows),
        "criterion_failures": [
            {k: r[k] for k in ("label", "rank", "p", "iota", "v_R", "local_tor", "v_K", "v_s2", "v_A", "v_fc")}
            for r in rows if not r["criterion_holds"]
        ],
        "tor_log_disagreements": [
            {k: r[k] for k in ("label", "rank", "p", "iota", "local_tor", "v_w1")}
            for r in rows if r["tor_log_agree"] == 0
        ],
        "by_rank": {},
        "by_rank_and_prime": {},
        "by_prime": {},
        "iota_zero_rows": [
            {k: r[k] for k in ("label", "N", "rank", "p", "m", "v_R", "local_tor", "v_K", "bucket")}
            for r in rows if r["iota"] == 0
        ],
        "vK_ge_2_count": sum(1 for r in rows if r["v_K"] >= 2),
        "vK_ge_2_drivers": dict(Counter(r["vK_ge2_driver"] for r in rows if r["v_K"] >= 2)),
        "vK_ge_2_rows": [
            {
                k: r[k]
                for k in (
                    "label", "N", "rank", "p", "m", "sha_an", "iota",
                    "v_R", "local_tor", "v_K", "bucket", "vK_ge2_driver",
                    "smith", "v_w1", "v_chi", "v_err", "v_c6", "v_s2", "v_fc",
                )
            }
            for r in rows if r["v_K"] >= 2
        ],
    }

    for rk in (2, 3):
        sub = [r for r in rows if r["rank"] == rk]
        summary["by_rank"][f"rank_{rk}"] = {
            "total": len(sub),
            "iota_1": sum(1 for r in sub if r["iota"] == 1),
            "iota_0": sum(1 for r in sub if r["iota"] == 0),
            "criterion_pass": sum(1 for r in sub if r["criterion_holds"]),
            "buckets": dict(Counter(r["bucket"] for r in sub)),
            "buckets_iota1": dict(Counter(r["bucket"] for r in sub if r["iota"] == 1)),
            "vK_dist": dict(sorted(Counter(r["v_K"] for r in sub).items())),
            "vR_dist": dict(sorted(Counter(r["v_R"] for r in sub).items())),
        }

    for p in (3, 5, 7, 11, 13):
        sub = [r for r in rows if r["p"] == p]
        summary["by_prime"][str(p)] = {
            "total": len(sub),
            "iota_0": sum(1 for r in sub if r["iota"] == 0),
            "criterion_pass": sum(1 for r in sub if r["criterion_holds"]),
            "buckets": dict(Counter(r["bucket"] for r in sub)),
            "v_s2_dist": dict(sorted(Counter(r["v_s2"] for r in sub).items())),
            "v_fc_dist": dict(sorted(Counter(r["v_fc"] for r in sub if r["iota"] == 1).items())),
        }

    for rk in (2, 3):
        for p in (3, 5, 7, 11, 13):
            sub = [r for r in rows if r["rank"] == rk and r["p"] == p]
            summary["by_rank_and_prime"][f"r{rk}_p{p}"] = {
                "total": len(sub),
                "iota_0": sum(1 for r in sub if r["iota"] == 0),
                "criterion_pass": sum(1 for r in sub if r["criterion_holds"]),
                "buckets": dict(Counter(r["bucket"] for r in sub)),
                "vK_ge2": sum(1 for r in sub if r["v_K"] >= 2),
            }

    (HERE / "census_results.json").write_text(
        json.dumps({"summary": summary, "rows": rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    (HERE / "census_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )

    print("\n=== SUMMARY ===")
    print(f"Criterion holds all: {summary['criterion_holds_all']} (failures: {len(summary['criterion_failures'])})")
    if summary["criterion_failures"]:
        for f in summary["criterion_failures"][:10]:
            print("  FAILURE:", f)
    print(f"Local torsion vs log_E disagreements: {len(summary['tor_log_disagreements'])}")
    print(f"iota = 0 rows: {len(summary['iota_zero_rows'])}")
    for rk in (2, 3):
        d = summary["by_rank"][f"rank_{rk}"]
        print(f"Rank {rk}: total={d['total']} (iota=1:{d['iota_1']}, iota=0:{d['iota_0']}), pass={d['criterion_pass']}/{d['total']}, buckets={d['buckets']}, vK={d['vK_dist']}")
    print("By prime:")
    for p in (3, 5, 7, 11, 13):
        d = summary["by_prime"][str(p)]
        print(f"  p={p:2d}: total={d['total']:2d}, iota0={d['iota_0']:2d}, pass={d['criterion_pass']:2d}/{d['total']:2d}, buckets={d['buckets']}, v_s2={d['v_s2_dist']}, v_fc={d['v_fc_dist']}")
    print(f"v_p(kappa) >= 2 total: {summary['vK_ge_2_count']}, drivers: {summary['vK_ge_2_drivers']}")


if __name__ == "__main__":
    main()
