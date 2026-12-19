#!/usr/bin/env python3
"""
Compile exact deduplicated summary statistics across all PARI/GP logs in verified_data/etale_isogeny/.
Outputs canonical JSON to summary.json (sorted keys, LF endings).
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def parse_logs() -> dict:
    # Deduplicate all directed p-isogeny edges by (src, dst, p)
    edges: dict[tuple[str, str, int], dict] = {}

    # 1. probe_edge.log (has anom, loc_im_ok, err_sl, err_GRK)
    lines = (HERE / "probe_edge.log").read_text(encoding="utf-8").splitlines()
    hdr = lines[0].split(",")[1:]
    for l in lines[1:]:
        if not l.startswith("E,"):
            continue
        vals = l.split(",")[1:]
        assert len(vals) == len(hdr)
        r = dict(zip(hdr, vals))
        for k in r:
            if k not in ("tag", "cls", "src", "dst", "kind"):
                r[k] = int(r[k])
        edges[(r["src"], r["dst"], r["p"])] = r

    # 2. hunt_eval.log (all anomalous)
    lines2 = (HERE / "hunt_eval.log").read_text(encoding="utf-8").splitlines()
    hdr2 = lines2[0].split(",")[1:]
    for l in lines2[1:]:
        if not l.startswith("E,"):
            continue
        vals = l.split(",")[1:]
        assert len(vals) == len(hdr2)
        r = dict(zip(hdr2, vals))
        for k in r:
            if k not in ("cls", "src", "dst", "kind"):
                r[k] = int(r[k])
        r["anom"] = 1
        r["loc_im_ok"] = -1
        edges.setdefault((r["src"], r["dst"], r["p"]), r)

    # 3. sweep_inputs.log
    lines3 = (HERE / "sweep_inputs.log").read_text(encoding="utf-8").splitlines()
    hdr3 = lines3[0].split(",")[1:]
    for l in lines3[1:]:
        if not l.startswith("E,"):
            continue
        vals = l.split(",")[1:]
        assert len(vals) == len(hdr3)
        r = dict(zip(hdr3, vals))
        for k in r:
            if k not in ("cls", "src", "dst", "kind"):
                r[k] = int(r[k])
        r["loc_im_ok"] = -1
        edges.setdefault((r["src"], r["dst"], r["p"]), r)

    # 4. analyze_11_classes.log
    lines4 = (HERE / "analyze_11_classes.log").read_text(encoding="utf-8").splitlines()
    curves4 = {}
    exp8_edges = []
    for l in lines4:
        if l.startswith("CURVE,"):
            p = l.split(",")[1:]
            curves4[p[0]] = {
                "tors": int(p[4]), "tam": int(p[5]), "sha_an": int(p[6]),
                "vG": int(p[12]), "vR": int(p[13]), "vK": int(p[14]),
            }
        elif l.startswith("EDGE,"):
            p = l.split(",")[1:]
            src, dst, pr = p[1], p[2], int(p[3])
            rec = {
                "cls": p[0], "src": src, "dst": dst, "p": pr, "r": int(p[4]),
                "anom": 1, "kind": p[5], "vu": int(p[6]), "rat_ker": int(p[7]),
                "a": int(p[8]), "ig_s": int(p[9]), "ig_d": int(p[10]),
                "if_s": int(p[11]), "if_d": int(p[12]), "lt_s": int(p[13]), "lt_d": int(p[14]),
                "tors_s": curves4[src]["tors"], "tors_d": curves4[dst]["tors"],
                "tam_s": curves4[src]["tam"], "tam_d": curves4[dst]["tam"],
                "vG_s": curves4[src]["vG"], "vG_d": curves4[dst]["vG"],
                "vR_s": curves4[src]["vR"], "vR_d": curves4[dst]["vR"],
                "vK_s": curves4[src]["vK"], "vK_d": curves4[dst]["vK"],
                "err_sl": min(int(p[15]), int(p[16])),
                "err_GRK": min(int(p[17]), int(p[18]), int(p[19])),
                "loc_im_ok": -1,
            }
            exp8_edges.append(rec)
            edges.setdefault((src, dst, pr), rec)

    all_list = list(edges.values())
    anom_all = [r for r in all_list if r["anom"] == 1]
    nonanom_all = [r for r in all_list if r["anom"] == 0]
    anom_et = [r for r in anom_all if r["kind"] == "etale"]
    anom_con = [r for r in anom_all if r["kind"] == "connected"]
    nonanom_et = [r for r in nonanom_all if r["kind"] == "etale"]

    good_d = [r for r in anom_et if r["tam_d"] % r["p"] != 0 and r["tors_d"] % r["p"] != 0]
    bad_d = [r for r in anom_et if r["tam_d"] % r["p"] == 0]
    loc_tested = [r for r in anom_et if r["loc_im_ok"] != -1]

    # Check exact formulas on every single edge
    for r in all_list:
        assert r["err_sl"] >= 20, f"s2/log error too large on {r}"
        assert r["err_GRK"] >= 14, f"G/R/K error too large on {r}"
        # Verify valuation shift formulas
        assert r["vR_d"] - r["vR_s"] == r["r"] - 2 * r["a"]
        assert r["vK_d"] - r["vK_s"] == 2 * r["vu"] + r["r"] - 1 - 2 * r["a"]

    # Check 2-step chains log
    chain_lines = [
        l for l in (HERE / "verify_cl_and_chains.log").read_text(encoding="utf-8").splitlines()
        if l.strip().startswith("CHAIN ")
    ]

    summary = {
        "pari_version": "2.19.1",
        "exp8_11_classes": {
            "classes": 11,
            "curves": len(curves4),
            "directed_p_isogeny_edges": len(exp8_edges),
            "etale_edges": sum(1 for r in exp8_edges if r["kind"] == "etale"),
            "connected_edges": sum(1 for r in exp8_edges if r["kind"] == "connected"),
            "min_s2_log_digits": min(r["err_sl"] for r in exp8_edges),
            "min_GRK_digits": min(r["err_GRK"] for r in exp8_edges),
        },
        "cremona_corpus_distinct_edges": {
            "total_directed": len(all_list),
            "anomalous_total": len(anom_all),
            "anomalous_etale": len(anom_et),
            "anomalous_connected": len(anom_con),
            "nonanomalous_total": len(nonanom_all),
            "nonanomalous_etale": len(nonanom_et),
            "min_s2_log_digits": min(r["err_sl"] for r in all_list),
            "min_GRK_digits": min(r["err_GRK"] for r in all_list),
            "exact_val_formula_pass": len(all_list),
            "anomalous_etale_by_rank_prime": {
                f"r{rk}_p{pr}": cnt
                for (rk, pr), cnt in sorted(Counter((r["r"], r["p"]) for r in anom_et).items())
            },
            "nonanomalous_etale_by_rank_prime": {
                f"r{rk}_p{pr}": cnt
                for (rk, pr), cnt in sorted(Counter((r["r"], r["p"]) for r in nonanom_et).items())
            },
            "anomalous_etale_src_local_tor_true": sum(1 for r in anom_et if r["lt_s"] == 1),
            "nonanomalous_etale_src_local_tor_false": sum(1 for r in nonanom_et if r["lt_s"] == 0),
            "anomalous_etale_monotonicity_pass": sum(1 for r in anom_et if r["if_d"] <= r["if_s"]),
            "anomalous_connected_monotonicity_pass": sum(1 for r in anom_con if r["if_d"] >= r["if_s"]),
            "local_kummer_image_equiv_tested": len(loc_tested),
            "local_kummer_image_equiv_pass": sum(1 for r in loc_tested if r["loc_im_ok"] == 1),
            "good_target_tam_and_tors_count": len(good_d),
            "good_target_a_eq_iota_full_pass": sum(1 for r in good_d if r["a"] == r["if_d"]),
            "good_target_a_if_dist": {
                f"a{a}_if{i}": cnt
                for (a, i), cnt in sorted(Counter((r["a"], r["if_d"]) for r in good_d).items())
            },
            "good_both_tam_a0_count": sum(
                1 for r in anom_et if r["a"] == 0 and r["tam_s"] % r["p"] != 0 and r["tam_d"] % r["p"] != 0
            ),
            "bad_target_tam_count": len(bad_d),
            "bad_target_iota0_count": sum(1 for r in bad_d if r["if_d"] == 0),
            "bad_target_iota0_vR_lt_0": sum(1 for r in bad_d if r["if_d"] == 0 and r["vR_d"] < 0),
            "bad_target_iota0_vK_lt_2": sum(1 for r in bad_d if r["if_d"] == 0 and r["vK_d"] < 2),
        },
        "twostep_etale_s2_mod_p2": {
            "chains_verified": len(chain_lines),
            "p3_chains": sum(1 for l in chain_lines if "(p=3)" in l),
            "p5_chains": sum(1 for l in chain_lines if "(p=5)" in l),
        },
        "class_group_witnesses_D_neg239": {
            "discriminant": -239,
            "class_group": [15],
            "ord_p3_in_Cl": 5,
            "dim_F3_Cl_mod_p3": 1,
            "witnesses": [
                {
                    "name": "37b1^(-239)",
                    "N": 2113477,
                    "p": 3,
                    "rank": 2,
                    "tam": [2, 2],
                    "tors": [1, 1],
                    "a": 1,
                    "iota_full": [0, 0],
                    "vG": [0, 0],
                    "vR": [0, 0],
                    "vK": [4, 3],
                },
                {
                    "name": "91b1^(-239)",
                    "N": 5198011,
                    "p": 3,
                    "rank": 2,
                    "tam": [2, 2],
                    "tors": [1, 1],
                    "a": 1,
                    "iota_full": [1, 0],
                    "vG": [-1, 0],
                    "vR": [0, 0],
                    "vK": [5, 4],
                },
            ],
        },
    }
    out = HERE / "summary.json"
    out.write_bytes((json.dumps(summary, indent=2, sort_keys=True) + "\n").encode("utf-8"))
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    parse_logs()
