#!/usr/bin/env python3
"""Cross-check p=3 algebraic identities across all 913 Experiment 8 p=3 pairs."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "experiments/anomalous_prime_census"))
from fetch_candidates import fetch_lines  # noqa: E402


def weierstrass_invs(a: list[int]) -> tuple[int, int, int, int, int, int]:
    a1, a2, a3, a4, a6 = a
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    c4 = b2 * b2 - 24 * b4
    disc = -b2 * b2 * b8 - 8 * b4**3 - 27 * b6 * b6 + 9 * b2 * b4 * b6
    return b2, b4, b6, b8, c4, disc


def main() -> None:
    rows = []
    with (ROOT / "verified_data/exp8_codex_audit/pairs.csv").open() as f:
        for r in csv.DictReader(f):
            if int(r["p"]) == 3:
                rows.append(r)

    blocks_needed = sorted({f"{(int(r['N']) // 10000) * 10000:05d}-{(int(r['N']) // 10000) * 10000 + 9999:05d}" for r in rows})
    ainvs_map: dict[str, list[int]] = {}
    for blk in blocks_needed:
        for line in fetch_lines(f"allgens/allgens.{blk}"):
            parts = line.split()
            if len(parts) < 5:
                continue
            lbl = f"{parts[0]}{parts[1]}{parts[2]}"
            ainvs_map[lbl] = [int(v) for v in parts[3].strip()[1:-1].split(",")]

    tot = 0
    bad_b2 = 0
    bad_vs2_b4 = 0
    bad_split_disc = 0
    bad_split_j = 0
    bad_m_sign = 0
    split_cnt = 0
    m3_cnt = 0
    m6_cnt = 0

    for r in rows:
        lbl = r["label"]
        a = ainvs_map[lbl]
        b2, b4, b6, b8, c4, disc = weierstrass_invs(a)
        m = int(r["m"])
        loc_tor = int(r["local_tor"])
        v_s2 = int(r["v_s2"])
        tot += 1
        if m == 3:
            m3_cnt += 1
        else:
            m6_cnt += 1
        if loc_tor == 1:
            split_cnt += 1

        # 1. b2 == 1 (mod 3)
        if b2 % 3 != 1:
            bad_b2 += 1
        # 2. v_3(s2) >= 1 <=> 3 | b4 (since s2 == b4/b2 mod 3)
        if (v_s2 >= 1) != (b4 % 3 == 0):
            bad_vs2_b4 += 1
        # 3. E(Q_3)[3] != 0 <=> Delta == +/-1 (mod 9) <=> j == +/-1 (mod 9)
        disc_ok = (disc * disc - 1) % 9 == 0
        # j = c4^3 / disc mod 9
        j_mod9 = (pow(c4, 3, 9) * pow(disc % 9, -1, 9)) % 9
        j_ok = j_mod9 in (1, 8)
        if disc_ok != (loc_tor == 1):
            bad_split_disc += 1
        if j_ok != (loc_tor == 1):
            bad_split_j += 1
        # 4. Exact sign: m=3 => disc == 1 (mod 3), m=6 => disc == 2 (mod 3);
        #    and if split: m=3 => j == 1 (mod 9), m=6 => j == 8 (mod 9)
        expected_mod3 = 1 if m == 3 else 2
        if disc % 3 != expected_mod3:
            bad_m_sign += 1
        if loc_tor == 1 and j_mod9 != (1 if m == 3 else 8):
            bad_m_sign += 1

    res = {
        "total_p3_pairs": tot,
        "m3_count": m3_cnt,
        "m6_count": m6_cnt,
        "split_count": split_cnt,
        "bad_b2_mod3": bad_b2,
        "bad_vs2_ge1_iff_3_div_b4": bad_vs2_b4,
        "bad_split_iff_disc_pm1_mod9": bad_split_disc,
        "bad_split_iff_j_pm1_mod9": bad_split_j,
        "bad_m_sign": bad_m_sign,
    }
    (OUT_DIR / "exp8_913_identities.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
