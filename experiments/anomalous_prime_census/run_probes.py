#!/usr/bin/env python3
"""
Exploratory probes (70/30 protocol) for Season 2 Experiment 8:
  Probe 1: Full Cremona 00000-09999 rank-2 stress test at p=3 (m=6 and m=3) & p=5 (m=5)
           (testing p=3 extension of Theorem C, v_3(s2) >= 0, First-Column Lemma, rank-2 'both' bucket, iota=0).
  Probe 2: Non-optimal rank-2 curves (curve_num >= 2, N < 10000) at anomalous p=3,5
           (testing étale p-isogeny mechanism forcing iota=0 and v_p(kappa) >= 2).
  Probe 3: Cremona rank-1 Sha_an = p^2 anomalous curves (N < 50000, p in {3,5,7}, p \nmid Tam)
           (separating intrinsic Sha[p^infty] = p^2 [46462a1: v_3(kappa)=0!] from isogeny-induced iota=0).
  Probe 4: Rank-2 p=3 'both' bucket v_3(R_gamma) = -1 vs >= 0 check on 10000-19999.
"""
from __future__ import annotations

import json
import subprocess
import time
from collections import Counter
from pathlib import Path

from fetch_candidates import count_points_fp, fetch_lines, parse_block, parse_proj_point
from run_census import DEFAULT_GP, classify_bucket, classify_vK_ge_2_driver, write_gp_input

HERE = Path(__file__).resolve().parent


def run_gp_census_on(cands: list[dict], tag: str) -> tuple[list[dict], list[str], float]:
    gp_in = HERE / f"_tmp_{tag}_in.txt"
    gp_src_path = HERE / f"_tmp_{tag}_eval.gp"
    write_gp_input(cands, gp_in)
    gp_src = (HERE / "census_eval.gp").read_text(encoding="utf-8")
    gp_src_path.write_text(
        gp_src.replace('readvec("candidates_gp.txt")', f'readvec("{gp_in.name}")'),
        encoding="utf-8",
    )
    t0 = time.perf_counter()
    proc = subprocess.run(
        [DEFAULT_GP, "-q", "-f", "-s", "256M", gp_src_path.name],
        cwd=str(HERE),
        capture_output=True,
        text=True,
        check=False,
    )
    dt = time.perf_counter() - t0
    gp_in.unlink(missing_ok=True)
    gp_src_path.unlink(missing_ok=True)
    if proc.returncode != 0:
        raise RuntimeError(f"GP failed on {tag}: {proc.stderr}")

    rows = []
    errors = []
    header = None
    int_fields = [
        "N", "rank", "p", "m", "ap", "tam", "tors", "sha_an",
        "iota", "local_tor", "tor_log_agree", "v_R", "v_K",
        "R_u2", "K_u2", "v_s2", "v_estar", "v_A", "v_w", "v_d",
        "v_w1", "v_A11", "v_fc", "v_chi", "v_err",
        "rank_A_mod_p", "rank_p2G_mod_p", "v_c6",
    ]
    for line in proc.stdout.splitlines():
        if line.startswith("HEADER,"):
            header = line.split(",")[1:]
        elif line.startswith("ROW,"):
            rec = dict(zip(header, line.split(",")[1:]))
            for f in int_fields:
                rec[f] = int(rec[f])
            rec["bucket"] = classify_bucket(rec["v_R"], rec["local_tor"])
            rec["criterion_holds"] = (rec["v_K"] >= 1) == ((rec["v_R"] >= -1) or (rec["local_tor"] == 1))
            rec["vK_ge2_driver"] = classify_vK_ge_2_driver(rec)
            rows.append(rec)
        elif line.startswith("ERROR,"):
            errors.append(line)
    return rows, errors, dt


def probe1_p3_and_p5m5() -> dict:
    recs = parse_block("00000-09999", {2}, cache_dir=None)
    cands = []
    for rec in recs:
        N = rec["conductor"]
        for p in (3, 5):
            if N % p == 0 or rec["tam"] % p == 0:
                continue
            m = count_points_fp(rec["ainvs"], p)
            ap = p + 1 - m
            if ap % p != 1:
                continue
            if p == 3 or (p == 5 and m == 5):
                item = dict(rec)
                item["p"] = p
                item["m"] = m
                item["ap"] = ap
                cands.append(item)
    rows, errors, dt = run_gp_census_on(cands, "p1")
    strata = {}
    for (p, m) in [(3, 6), (3, 3), (5, 5)]:
        sub = [r for r in rows if r["p"] == p and r["m"] == m]
        strata[f"p{p}_m{m}"] = {
            "total": len(sub),
            "iota_0": sum(1 for r in sub if r["iota"] == 0),
            "iota_1": sum(1 for r in sub if r["iota"] == 1),
            "criterion_pass": sum(1 for r in sub if r["criterion_holds"]),
            "tor_log_disagree": sum(1 for r in sub if r["tor_log_agree"] == 0),
            "buckets_all": dict(Counter(r["bucket"] for r in sub)),
            "buckets_iota1": dict(Counter(r["bucket"] for r in sub if r["iota"] == 1)),
            "v_s2_dist": dict(sorted(Counter(r["v_s2"] for r in sub).items())),
            "v_fc_dist": dict(sorted(Counter(r["v_fc"] for r in sub if r["iota"] == 1).items())),
            "vK_ge2_drivers": dict(Counter(r["vK_ge2_driver"] for r in sub if r["v_K"] >= 2)),
        }
    return {
        "total": len(rows),
        "errors": errors,
        "elapsed_sec": round(dt, 3),
        "criterion_pass_all": all(r["criterion_holds"] for r in rows),
        "strata": strata,
        "iota0_rows": [
            {k: r[k] for k in ("label", "N", "p", "m", "tors", "tam", "iota", "v_R", "local_tor", "v_K", "bucket")}
            for r in rows if r["iota"] == 0
        ],
        "rank2_both_iota1_rows": [
            {k: r[k] for k in ("label", "N", "p", "m", "v_R", "local_tor", "v_K", "smith", "v_A11", "v_w1", "v_chi", "v_err")}
            for r in rows if r["bucket"] == "both" and r["iota"] == 1
        ],
    }


def probe2_nonoptimal_isogeny_iota0() -> dict:
    bsd_lines = fetch_lines("allbsd/allbsd.00000-09999")
    gen_lines = fetch_lines("allgens/allgens.00000-09999")
    gen_map = {}
    for line in gen_lines:
        parts = line.split()
        if len(parts) >= 8 and parts[4] == "2":
            gen_map[f"{parts[0]}{parts[1]}{parts[2]}"] = [parse_proj_point(parts[6]), parse_proj_point(parts[7])]
    cands = []
    for line in bsd_lines:
        parts = line.split()
        if len(parts) < 11 or parts[4] != "2" or parts[2] == "1":
            continue
        N = int(parts[0])
        tam = int(parts[6])
        ainvs = [int(x) for x in parts[3][1:-1].split(",")]
        lbl = f"{parts[0]}{parts[1]}{parts[2]}"
        for p in (3, 5):
            if N % p == 0 or tam % p == 0:
                continue
            m = count_points_fp(ainvs, p)
            ap = p + 1 - m
            if ap % p != 1:
                continue
            cands.append({
                "label": lbl, "conductor": N, "rank": 2, "p": p, "m": m, "ap": ap,
                "tam": tam, "tors": int(parts[5]), "sha_an": int(round(float(parts[10]))),
                "ainvs": ainvs, "gens": gen_map[lbl],
            })
    rows, errors, dt = run_gp_census_on(cands, "p2")
    return {
        "total": len(rows),
        "errors": errors,
        "elapsed_sec": round(dt, 3),
        "criterion_pass_all": all(r["criterion_holds"] for r in rows),
        "iota0_rows": [
            {k: r[k] for k in ("label", "N", "p", "m", "tors", "tam", "sha_an", "iota", "v_R", "local_tor", "v_K", "bucket")}
            for r in rows if r["iota"] == 0
        ],
    }


def probe3_rank1_sha_p2() -> dict:
    hits = []
    for blk in ["00000-09999", "10000-19999", "20000-29999", "30000-39999", "40000-49999"]:
        bsd = fetch_lines(f"allbsd/allbsd.{blk}")
        gens = fetch_lines(f"allgens/allgens.{blk}")
        cls_counts = Counter()
        bmap = {}
        for line in bsd:
            parts = line.split()
            if len(parts) < 11:
                continue
            cls_counts[f"{parts[0]}{parts[1]}"] += 1
            if parts[4] != "1":
                continue
            sha = int(round(float(parts[10])))
            if sha not in (9, 25, 49):
                continue
            p = {9: 3, 25: 5, 49: 7}[sha]
            N = int(parts[0])
            tam = int(parts[6])
            if N % p == 0 or tam % p == 0:
                continue
            ainvs = [int(x) for x in parts[3][1:-1].split(",")]
            m = count_points_fp(ainvs, p)
            if (p + 1 - m) % p != 1:
                continue
            lbl = f"{parts[0]}{parts[1]}{parts[2]}"
            bmap[lbl] = {
                "label": lbl, "cls": f"{parts[0]}{parts[1]}", "curve_num": int(parts[2]),
                "N": N, "p": p, "m": m, "ap": p + 1 - m, "tam": tam,
                "tors": int(parts[5]), "sha_an": sha, "ainvs": ainvs,
            }
        for rec in bmap.values():
            rec["iso_size"] = cls_counts[rec["cls"]]
        if not bmap:
            continue
        for line in gens:
            parts = line.split()
            if len(parts) < 7:
                continue
            lbl = f"{parts[0]}{parts[1]}{parts[2]}"
            if lbl in bmap:
                rec = bmap[lbl]
                rec["gens"] = [parse_proj_point(parts[6])]
                hits.append(rec)

    gp_rows = "[" + ",".join(
        f'["{c["label"]}",{c["N"]},{c["p"]},{c["m"]},{c["tam"]},{c["tors"]},{c["sha_an"]},{c["iso_size"]},{c["curve_num"]},{c["ainvs"]},[[{c["gens"][0][0]},{c["gens"][0][1]}]]]'
        for c in hits
    ) + "]"
    gp_code = r'''
has_local_p_torsion(E, p) = {
  my(f = elldivpol(E, p), rts = polrootspadic(f, p, 14), x, disc_y);
  for(i = 1, #rts,
    x = rts[i];
    disc_y = 4*(x^3 + E.a2*x^2 + E.a4*x + E.a6) + (E.a1*x + E.a3)^2;
    if(issquare(disc_y), return(1));
  );
  0;
};
{
  my(rows = ''' + gp_rows + r''');
  for(i = 1, #rows,
    my(lbl,N,p,m,tam,tors,sha,isz,cnum,aa,B);
    [lbl,N,p,m,tam,tors,sha,isz,cnum,aa,B] = rows[i];
    my(E = ellinit(aa), C = ellinit(aa, p), h = m/p, n = 22);
    my(Q = if(denominator(B[1][1])%p==0, [0], ellmul(C, Mod(B[1], p), h)));
    my(iota = if(Q == [0], 0, 1));
    my(L = log(1 + p + O(p^n)), H = ellpadicheightmatrix(E, p, n, B), s2 = ellpadics2(E, p, n));
    my(G = (H[1] - s2*H[2])/L, R = G[1,1]);
    my(z = ellpadiclog(E, p, n, ellmul(E, B[1], m))/m);
    my(K = z^2, lt = has_local_p_torsion(E, p));
    printf("R1,%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
      lbl, N, p, m, tam, tors, sha, isz, cnum, iota, lt, valuation(R, p), valuation(K, p));
  );
}
quit;
'''
    proc = subprocess.run([DEFAULT_GP, "-q", "-f"], input=gp_code, capture_output=True, text=True, check=True)
    out_rows = []
    for line in proc.stdout.splitlines():
        if line.startswith("R1,"):
            parts = line.split(",")[1:]
            r = {
                "label": parts[0], "N": int(parts[1]), "p": int(parts[2]), "m": int(parts[3]),
                "tam": int(parts[4]), "tors": int(parts[5]), "sha_an": int(parts[6]),
                "iso_size": int(parts[7]), "curve_num": int(parts[8]), "iota": int(parts[9]),
                "local_tor": int(parts[10]), "v_R": int(parts[11]), "v_K": int(parts[12]),
            }
            r["criterion_holds"] = (r["v_K"] >= 1) == ((r["v_R"] >= -1) or (r["local_tor"] == 1))
            out_rows.append(r)
    return {
        "total": len(out_rows),
        "criterion_pass_all": all(r["criterion_holds"] for r in out_rows),
        "intrinsic_sha_rows": [r for r in out_rows if r["iso_size"] == 1],
        "isogeny_sha_rows": [r for r in out_rows if r["iso_size"] > 1],
    }


def probe4_rank2_p3_both_vR() -> dict:
    recs = parse_block("10000-19999", {2}, cache_dir=None)
    cands = []
    for rec in recs:
        N = rec["conductor"]
        if N % 3 == 0 or rec["tam"] % 3 == 0:
            continue
        m = count_points_fp(rec["ainvs"], 3)
        if (4 - m) % 3 == 1:
            item = dict(rec)
            item["p"] = 3
            item["m"] = m
            item["ap"] = 4 - m
            cands.append(item)
    rows, errors, dt = run_gp_census_on(cands, "p4")
    both_i1 = [r for r in rows if r["bucket"] == "both" and r["iota"] == 1]
    return {
        "total_p3_10k_20k": len(rows),
        "errors": errors,
        "elapsed_sec": round(dt, 3),
        "criterion_pass_all": all(r["criterion_holds"] for r in rows),
        "iota0_count": sum(1 for r in rows if r["iota"] == 0),
        "iota0_rows": [
            {k: r[k] for k in ("label", "N", "m", "tors", "v_R", "local_tor", "v_K")}
            for r in rows if r["iota"] == 0
        ],
        "both_iota1_count": len(both_i1),
        "both_iota1_vR_dist": dict(sorted(Counter(r["v_R"] for r in both_i1).items())),
        "both_iota1_vR_neg1_samples": [
            {k: r[k] for k in ("label", "N", "m", "v_R", "local_tor", "v_K", "smith", "v_A11", "v_w1", "v_chi")}
            for r in both_i1 if r["v_R"] == -1
        ][:8],
        "both_iota1_vR_ge0_samples": [
            {k: r[k] for k in ("label", "N", "m", "v_R", "local_tor", "v_K", "smith", "v_A11", "v_w1", "v_chi")}
            for r in both_i1 if r["v_R"] >= 0
        ][:8],
    }


def main():
    t0 = time.perf_counter()
    print("Running Probe 1 (00000-09999 rank-2 p=3 m=3,6 & p=5 m=5)...")
    p1 = probe1_p3_and_p5m5()
    print(f"  Probe 1: {p1['total']} rows, pass={p1['criterion_pass_all']}, {p1['elapsed_sec']}s")

    print("Running Probe 2 (00000-09999 non-optimal rank-2 p=3,5 isogeny iota=0)...")
    p2 = probe2_nonoptimal_isogeny_iota0()
    print(f"  Probe 2: {p2['total']} rows, pass={p2['criterion_pass_all']}, iota=0 hits={len(p2['iota0_rows'])}")

    print("Running Probe 3 (00000-49999 rank-1 Sha=p^2 anomalous p=3,5,7)...")
    p3 = probe3_rank1_sha_p2()
    print(f"  Probe 3: {p3['total']} rows, pass={p3['criterion_pass_all']}, intrinsic={len(p3['intrinsic_sha_rows'])}, isogeny={len(p3['isogeny_sha_rows'])}")

    print("Running Probe 4 (10000-19999 rank-2 p=3 'both' bucket v_3(R) distribution)...")
    p4 = probe4_rank2_p3_both_vR()
    print(f"  Probe 4: {p4['total_p3_10k_20k']} rows, pass={p4['criterion_pass_all']}, both(iota=1)={p4['both_iota1_count']}, vR_dist={p4['both_iota1_vR_dist']}, iota0={p4['iota0_count']}")

    out = {
        "total_elapsed_sec": round(time.perf_counter() - t0, 3),
        "probe1_p3_p5m5_rank2_10k": p1,
        "probe2_nonoptimal_isogeny_iota0": p2,
        "probe3_rank1_sha_p2_anomalous": p3,
        "probe4_rank2_p3_both_10k_20k": p4,
    }
    out_path = HERE / "exploratory_probes.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path} (total {out['total_elapsed_sec']}s)")


if __name__ == "__main__":
    main()
