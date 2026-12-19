#!/usr/bin/env python3
"""Extract Experiment 8 p=3 edge cases and global p-torsion test curves from Cremona ecdata."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "experiments/anomalous_prime_census"))
from fetch_candidates import count_points_fp, fetch_lines, parse_proj_point  # noqa: E402


def parse_allgens_block(block: str) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for line in fetch_lines(f"allgens/allgens.{block}"):
        parts = line.split()
        if len(parts) < 5:
            continue
        N = int(parts[0])
        lbl = f"{parts[0]}{parts[1]}{parts[2]}"
        ainvs = [int(x) for x in parts[3][1:-1].split(",")]
        rk = int(parts[4])
        gens = [parse_proj_point(tok) for tok in parts[6 : 6 + rk]]
        out[lbl] = {"label": lbl, "conductor": N, "rank": rk, "ainvs": ainvs, "gens": gens}
    return out


def parse_allbsd_block(block: str) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for line in fetch_lines(f"allbsd/allbsd.{block}"):
        parts = line.split()
        if len(parts) < 10:
            continue
        lbl = f"{parts[0]}{parts[1]}{parts[2]}"
        tors = int(parts[5])
        tam = int(parts[6])
        out[lbl] = {"tam": tam, "tors": tors}
    return out


def fmt_gp_row(tag: str, lbl: str, N: int, rk: int, p: int, m: int, tam: int, tors: int, ainvs: list[int], gens: list[list[str]]) -> str:
    aa = "[" + ",".join(str(v) for v in ainvs) + "]"
    pts = "[" + ",".join(f"[{pt[0]},{pt[1]}]" for pt in gens) + "]"
    return f'["{tag}","{lbl}",{N},{rk},{p},{m},{tam},{tors},{aa},{pts}]'


def main() -> None:
    cand_data = json.loads((ROOT / "experiments/anomalous_prime_census/candidates.json").read_text())
    r3_p3 = [x for x in cand_data["candidates"] if x["rank"] == 3 and x["p"] == 3]
    excl3_meta = [x for x in cand_data["excluded_tam"] if x["p"] == 3]

    # Fetch Cremona blocks
    g0 = parse_allgens_block("00000-09999")
    b0 = parse_allbsd_block("00000-09999")
    g1 = parse_allgens_block("10000-19999")
    b1 = parse_allbsd_block("10000-19999")
    g2 = parse_allgens_block("20000-29999")
    b2 = parse_allbsd_block("20000-29999")
    g4 = parse_allgens_block("40000-49999")
    b4 = parse_allbsd_block("40000-49999")

    all_g = {**g0, **g1, **g2, **g4}
    all_b = {**b0, **b1, **b2, **b4}

    lines: list[str] = []

    # 1. Three rational 3-torsion rank-2 curves
    for lbl in ("4123c1", "7826f1", "9842d1"):
        g, b = all_g[lbl], all_b[lbl]
        m = count_points_fp(g["ainvs"], 3)
        lines.append(fmt_gp_row("tors3", lbl, g["conductor"], g["rank"], 3, m, b["tam"], b["tors"], g["ainvs"], g["gens"]))

    # 2. All 15 rank-3 p=3 curves
    for x in r3_p3:
        lines.append(fmt_gp_row("r3_p3", x["label"], x["conductor"], x["rank"], 3, x["m"], x["tam"], x["tors"], x["ainvs"], x["gens"]))

    # 3. Sample 12 rank-2 m=3 (a_3 = +1) curves from 00000-09999 (optimal, 3 nmid Tam)
    m3_found = []
    for lbl, g in g0.items():
        if g["rank"] != 2 or not lbl.endswith("1") or lbl[-2].isdigit():
            # Only optimal curves ending in digit '1' after class letters
            if not (g["rank"] == 2 and lbl.endswith("1") and not lbl[-2].isdigit()):
                continue
        if g["conductor"] % 3 == 0:
            continue
        b = b0[lbl]
        if b["tam"] % 3 == 0:
            continue
        m = count_points_fp(g["ainvs"], 3)
        if m == 3:
            m3_found.append(lbl)
            lines.append(fmt_gp_row("m3_p3", lbl, g["conductor"], g["rank"], 3, m, b["tam"], b["tors"], g["ainvs"], g["gens"]))
            if len(m3_found) >= 12:
                break

    # 4. Notable curves (389a1, 433a1, 794a1, 15040bk1, 19844d1, 46462a1)
    for lbl in ("389a1", "433a1", "794a1", "15040bk1", "19844d1", "46462a1"):
        g, b = all_g[lbl], all_b[lbl]
        m = count_points_fp(g["ainvs"], 3)
        lines.append(fmt_gp_row("notable", lbl, g["conductor"], g["rank"], 3, m, b["tam"], b["tors"], g["ainvs"], g["gens"]))

    # 5. All 10 excluded 3|Tam curves
    for x in excl3_meta:
        lbl = x["label"]
        g, b = all_g[lbl], all_b[lbl]
        m = count_points_fp(g["ainvs"], 3)
        lines.append(fmt_gp_row("excl_tam3", lbl, g["conductor"], g["rank"], 3, m, b["tam"], b["tors"], g["ainvs"], g["gens"]))

    (OUT_DIR / "edge_cases_gp.txt").write_text("\n".join(lines) + "\n", encoding="ascii")

    # 6. Exploratory Probe 1: Global p-torsion curves (p in {3, 5, 7}, rank >= 1, N < 10000)
    # Collect up to 60 with p nmid Tam and up to 40 with p | Tam per prime p in {3, 5, 7}
    probe_lines: list[str] = []
    counts = {}
    for p in (3, 5, 7):
        ok_cnt = 0
        tam_cnt = 0
        for lbl, g in g0.items():
            if g["rank"] < 1 or g["conductor"] % p == 0:
                continue
            b = b0[lbl]
            if b["tors"] % p != 0:
                continue
            m = count_points_fp(g["ainvs"], p)
            if m % p != 0:
                continue  # should not happen for good reduction since E_1 is p-torsion-free
            if b["tam"] % p != 0:
                if ok_cnt < 60:
                    ok_cnt += 1
                    probe_lines.append(fmt_gp_row("tors_ok", lbl, g["conductor"], g["rank"], p, m, b["tam"], b["tors"], g["ainvs"], g["gens"]))
            else:
                if tam_cnt < 40:
                    tam_cnt += 1
                    probe_lines.append(fmt_gp_row("tors_tam", lbl, g["conductor"], g["rank"], p, m, b["tam"], b["tors"], g["ainvs"], g["gens"]))
        counts[p] = (ok_cnt, tam_cnt)

    (OUT_DIR / "global_tors_probe_gp.txt").write_text("\n".join(probe_lines) + "\n", encoding="ascii")
    print(f"Wrote {len(lines)} edge cases (m3 sample: {m3_found[:5]}...)")
    print(f"Wrote {len(probe_lines)} global p-torsion probe rows: {counts}")


if __name__ == "__main__":
    main()
