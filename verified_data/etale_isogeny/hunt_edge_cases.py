#!/usr/bin/env python3
"""
Step 3: Targeted Cremona hunt for edge cases of the étale p-isogeny mechanism:
  1. Rank >= 2 at p in {3, 5, 7} (especially p = 5, 7 and rank 3!)
  2. Non-rational-torsion étale p-isogenies (E(Q)[p] = 0) with a = 0, 1, ..., r
  3. Mixed-index iota-drop: r >= 2, 1 <= a <= r-1, iota(E) = 1 -> iota(E') = 0
  4. Target with p | Tam(E') and iota(E') = 0 (testing if v_p(R) < 0 or v_p(K) < 2 occurs!)
  5. Double-good-Tamagawa (p \nmid Tam(E), p \nmid Tam(E')) across a in {0, ..., r}
  6. Non-anomalous good ordinary controls at p in {3, 5, 7}
  7. Two-step étale p^2-isogeny chains: verify mod-p^2 algebraic s_2 formula!

Caches fetched Cremona blocks under the conversation scratch dir to avoid cluttering the repo.
"""
from __future__ import annotations

import json
import subprocess
import sys
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "experiments/anomalous_prime_census"))
from fetch_candidates import count_points_fp, parse_proj_point  # noqa: E402

RAW_BASE = "https://raw.githubusercontent.com/JohnCremona/ecdata/master"
CACHE_DIR = Path(r"C:\Users\BanyAI\.gemini\antigravity\brain\d759aa17-7d73-4341-965a-8d09aba694b4\scratch\ecdata_cache")
DEFAULT_GP = str(
    Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
)


def fetch_cached(relpath: str) -> list[str]:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    p = CACHE_DIR / relpath.replace("/", "_")
    if p.exists():
        return p.read_text(encoding="ascii").splitlines()
    url = f"{RAW_BASE}/{relpath}"
    req = urllib.request.Request(url, headers={"User-Agent": "bsd-rank2-research-etale"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        text = resp.read().decode("ascii")
    p.write_text(text, encoding="ascii")
    return text.splitlines()


def scan_blocks(blocks: list[str], target_ranks: set[int]) -> list[dict]:
    """Find multi-curve isogeny classes of target_ranks that have an anomalous prime p in {3,5,7}."""
    results = []
    for blk in blocks:
        bsd_lines = fetch_cached(f"allbsd/allbsd.{blk}")
        gen_lines = fetch_cached(f"allgens/allgens.{blk}")
        cls_members: dict[str, list[dict]] = defaultdict(list)
        for line in bsd_lines:
            parts = line.split()
            if len(parts) < 11:
                continue
            rk = int(parts[4])
            if rk not in target_ranks:
                continue
            cls = f"{parts[0]}{parts[1]}"
            lbl = f"{cls}{parts[2]}"
            cls_members[cls].append({
                "label": lbl,
                "num": int(parts[2]),
                "N": int(parts[0]),
                "rank": rk,
                "ainvs": [int(x) for x in parts[3][1:-1].split(",")],
                "tors": int(parts[5]),
                "tam": int(parts[6]),
                "sha_an": int(round(float(parts[10]))),
            })

        # Keep only multi-curve classes with an anomalous prime p in {3, 5, 7}
        interesting_cls: dict[str, tuple[list[int], list[dict]]] = {}
        for cls, members in cls_members.items():
            if len(members) < 2:
                continue
            N = members[0]["N"]
            aa0 = members[0]["ainvs"]
            anom_ps = []
            for p in (3, 5, 7):
                if N % p == 0:
                    continue
                m = count_points_fp(aa0, p)
                if (p + 1 - m) % p == 1:
                    anom_ps.append(p)
            if not anom_ps:
                continue
            # Quick heuristic filter: keep all rank >= 3; for rank 2 keep all with p in (5,7),
            # or if p=3 keep classes with size >= 2 (we filter by ellisomat in GP!)
            # Actually for rank 2 at p=3, 2-isogeny classes are numerous, so skip size==2 where tors%2==0 and tam_ratio is a 2-power?
            # No: a class with tors=2 can STILL have a 3-isogeny (like 7406d)! Just check if size==2 and p=3: keep all up to N<50000, or filter smartly.
            interesting_cls[cls] = (anom_ps, sorted(members, key=lambda x: x["num"]))

        if not interesting_cls:
            continue

        # Attach generators
        needed_lbls = {m["label"]: m for _, (_, ms) in interesting_cls.items() for m in ms}
        for line in gen_lines:
            parts = line.split()
            if len(parts) < 7:
                continue
            lbl = f"{parts[0]}{parts[1]}{parts[2]}"
            if lbl in needed_lbls:
                m = needed_lbls[lbl]
                rk = m["rank"]
                m["gens"] = [parse_proj_point(parts[6 + i]) for i in range(rk)]

        for cls, (anom_ps, ms) in sorted(interesting_cls.items()):
            if all("gens" in m for m in ms):
                results.append({"cls": cls, "rank": ms[0]["rank"], "anom_ps": anom_ps, "members": ms})
    return results


GP_FILTER_AND_EVAL = r'''
check(ok, msg) = if(!ok, error(msg));

has_local_p_torsion(E, p) = {
  my(f = elldivpol(E, p), rts = polrootspadic(f, p, 14), x, disc_y);
  for(i = 1, #rts,
    x = rts[i];
    disc_y = 4*(x^3 + E.a2*x^2 + E.a4*x + E.a6) + (E.a1*x + E.a3)^2;
    if(issquare(disc_y), return(1));
  );
  0;
};

redpt(C, P, p, h) = if(P == [0] || denominator(P[1]) % p == 0, [0], ellmul(C, Mod(P, p), h));

compute_iota_gen(C, B, p, h) = {
  for(i = 1, #B, if(redpt(C, B[i], p, h) != [0], return(1)));
  0;
};

compute_iota_full(E, C, B, p, h) = {
  if(compute_iota_gen(C, B, p, h) == 1, return(1));
  if(elltors(E)[1] % p == 0, return(1));
  0;
};

express_in_basis(Ep, Bp, Q) = {
  my(r = #Bp, M = ellheightmatrix(Ep, Bp));
  my(v = vector(r, i, ellheight(Ep, Bp[i], Q))~);
  my(c_real = matsolve(M, v));
  my(c = vector(r, i, round(c_real[i])));
  my(R = [0]);
  for(i = 1, r, R = elladd(Ep, R, ellmul(Ep, Bp[i], c[i])));
  my(diff = ellsub(Ep, Q, R));
  check(ellorder(Ep, diff) > 0, "express_in_basis failed");
  [c, ellorder(Ep, diff)];
};

kernel_d_inf(E, f, p) = {
  my(rts = polrootsreal(f));
  for(i = 1, #rts,
    my(xr = rts[i]);
    my(dy = 4*(xr^3 + E.a2*xr^2 + E.a4*xr + E.a6) + (E.a1*xr + E.a3)^2);
    if(dy >= -1e-20, return(p));
  );
  1;
};

kernel_is_rational(E, f) = {
  my(fac = factor(f));
  for(i = 1, matsize(fac)[1],
    if(poldegree(fac[i, 1]) == 1,
      my(xq = -polcoef(fac[i, 1], 0) / polcoef(fac[i, 1], 1));
      my(dy = 4*(xq^3 + E.a2*xq^2 + E.a4*xq + E.a6) + (E.a1*xq + E.a3)^2);
      if(issquare(dy), return(1));
    );
  );
  0;
};

eval_class_at_p(cls, members, p, n) = {
  my(nM = #members, rk = #members[1][6]);
  my(E0 = ellinit(members[1][2]));
  my(M0 = ellisomat(E0, p, 1));
  if(#M0[1] <= 1, return(0));

  my(data = vector(nM));
  for(i = 1, nM,
    my(lbl, aa, tors, tam, sha_an, B);
    [lbl, aa, tors, tam, sha_an, B] = members[i];
    my(E = ellinit(aa), C = ellinit(aa, p));
    my(m = ellcard(C), h = m / p);
    my(L = log(1 + p + O(p^n)));
    my(H = ellpadicheightmatrix(E, p, n, B), s2 = ellpadics2(E, p, n));
    my(z = vector(rk, t, ellpadiclog(E, p, n, ellmul(E, B[t], m)) / m)~);
    my(G = (H[1] - s2 * H[2]) / L);
    my(R = matdet(G), K = z~ * matadjoint(G) * z);
    my(lt = has_local_p_torsion(E, p));
    my(ig = compute_iota_gen(C, B, p, h));
    my(ifull = compute_iota_full(E, C, B, p, h));
    data[i] = [E, C, B, m, s2, z, G, R, K, lt, ig, ifull, tors, tam, sha_an, lbl,
               valuation(G, p), valuation(R, p), valuation(K, p),
               vecmin(apply(t -> valuation(t, p), Vec(z)))];
  );

  for(i = 1, nM,
    my(Di = data[i], Ei = Di[1], Bi = Di[3], mi = Di[4]);
    my(M = ellisomat(Ei, p));
    for(k = 1, #M[1],
      if(M[2][1, k] != p, next);
      my(Ek_raw = ellinit(M[1][k][1]), f = M[1][k][2][3]);
      my(j = 0);
      for(t = 1, nM, if(ellisisom(Ek_raw, data[t][1]) != 0, j = t; break));
      if(j == 0, next);
      my(Dj = data[j], Ej = Dj[1], Bj = Dj[3]);
      my([Ev_a, phi_v] = ellisogeny(Ei, f));
      my(Ev = ellinit(Ev_a), ur = ellisisom(Ev, Ej));
      my(u = ur[1], r_shift = ur[2]);
      my(degf = poldegree(f));
      my(sigx = -2 * polcoef(f, degf - 1) / pollead(f));
      my(vu = valuation(u, p));
      my(kind = if(vu == 0, "etale", "connected"));
      my(rat_ker = kernel_is_rational(Ei, f));
      my(d_inf = kernel_d_inf(Ei, f, p));

      my(s2_pred = (p / u^2) * Di[5] + (sigx + r_shift) / u^2);
      my(v_s2_err = valuation(Dj[5] - s2_pred, p));

      my(Mphi = matrix(rk, rk), min_log_err = 999);
      for(c = 1, rk,
        my(Q = ellchangepoint(ellisogenyapply(phi_v, Bi[c]), ur));
        my([coords, tord] = express_in_basis(Ej, Bj, Q));
        for(row = 1, rk, Mphi[row, c] = coords[row]);
        my(zQ = ellpadiclog(Ej, p, n, ellmul(Ej, Q, mi)) / mi);
        my(zP = Di[6][c]);
        my(lerr = valuation(zQ - u * zP, p) - valuation(u * zP, p));
        min_log_err = min(min_log_err, lerr);
      );
      my(I_phi = abs(matdet(Mphi)), a_idx = valuation(I_phi, p));
      check(I_phi == p^a_idx, "index not p-power");

      my(G_diff = Mphi~ * Dj[7] * Mphi - p * Di[7]);
      my(v_G_err = valuation(G_diff, p) - valuation(p * Di[7], p));
      my(R_pred = p^(rk - 2*a_idx) * Di[8]);
      my(K_pred = u^2 * p^(rk - 1 - 2*a_idx) * Di[9]);
      my(v_R_err = valuation(Dj[8] - R_pred, p) - valuation(R_pred, p));
      my(v_K_err = valuation(Dj[9] - K_pred, p) - valuation(K_pred, p));

      printf("E,%s,%s,%s,%d,%d,%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
        cls, Di[16], Dj[16], p, rk, kind, vu, rat_ker, d_inf, a_idx,
        Di[13], Dj[13], Di[14], Dj[14], Di[15], Dj[15],
        Di[11], Dj[11], Di[12], Dj[12], Di[10], Dj[10],
        Di[17], Dj[17], Di[18], Dj[18], Di[19], Dj[19],
        min(v_s2_err, min_log_err), min(v_G_err, min(v_R_err, v_K_err)),
        if(Di[14]%p==0, 1, 0)*2 + if(Dj[14]%p==0, 1, 0));
    );
  );
  1;
};

{
  my(items = readvec("hunt_gp.txt"));
  print("HDR,cls,src,dst,p,r,kind,vu,rat_ker,d_inf,a,tors_s,tors_d,tam_s,tam_d,sha_s,sha_d,ig_s,ig_d,if_s,if_d,lt_s,lt_d,vG_s,vG_d,vR_s,vR_d,vK_s,vK_d,err_sl,err_GRK,tam_mask");
  for(i = 1, #items,
    my(cls = items[i][1], ps = items[i][2], members = items[i][3]);
    for(j = 1, #ps,
      eval_class_at_p(cls, members, ps[j], 22);
    );
  );
  print("DONE");
}
quit;
'''


def main() -> None:
    blocks_r2 = ["00000-09999", "10000-19999", "20000-29999", "30000-39999", "40000-49999"]
    blocks_r3 = [
        "00000-09999", "10000-19999", "20000-29999", "30000-39999", "40000-49999",
        "50000-59999", "60000-69999", "70000-79999", "80000-89999", "90000-99999",
        "100000-109999", "110000-119999", "120000-129999", "130000-139999", "140000-149999",
        "150000-159999", "160000-169999", "170000-179999", "180000-189999", "190000-199999",
    ]
    print("Scanning Cremona rank 2 (N < 50,000) and rank 3 (N < 200,000)...")
    r2_items = scan_blocks(blocks_r2, {2})
    r3_items = scan_blocks(blocks_r3, {3})
    print(f"Candidate multi-curve anomalous classes: rank 2 = {len(r2_items)}, rank 3 = {len(r3_items)}")

    # For rank 2: keep all p in {5, 7} across 0-50k, and p=3 across 0-30k (to stay well under 90s!)
    filtered = []
    for item in r2_items:
        ps = []
        N = item["members"][0]["N"]
        for p in item["anom_ps"]:
            if p in (5, 7) or N < 30000:
                ps.append(p)
        if ps:
            filtered.append((item["cls"], ps, item["members"]))
    for item in r3_items:
        filtered.append((item["cls"], item["anom_ps"], item["members"]))

    print(f"Sending {len(filtered)} classes to PARI/GP...")
    lines = []
    for cls, ps, members in filtered:
        mlist = []
        for m in members:
            aa = "[" + ",".join(str(x) for x in m["ainvs"]) + "]"
            pts = "[" + ",".join(f"[{pt[0]},{pt[1]}]" for pt in m["gens"]) + "]"
            mlist.append(f'["{m["label"]}",{aa},{m["tors"]},{m["tam"]},{m["sha_an"]},{pts}]')
        pstr = "[" + ",".join(str(p) for p in ps) + "]"
        lines.append(f'["{cls}",{pstr},[' + ",".join(mlist) + "]]")

    (HERE / "hunt_gp.txt").write_text("\n".join(lines) + "\n", encoding="ascii")
    (HERE / "hunt_eval.gp").write_text(GP_FILTER_AND_EVAL, encoding="ascii")

    proc = subprocess.run(
        [DEFAULT_GP, "-q", "-f", "-s", "256M", "hunt_eval.gp"],
        cwd=str(HERE),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or "DONE" not in proc.stdout:
        print("STDERR:", proc.stderr[-2000:])
        print("STDOUT:", proc.stdout[-2000:])
        raise SystemExit(1)

    (HERE / "hunt_eval.log").write_text(proc.stdout, encoding="utf-8")

    header = None
    rows = []
    for line in proc.stdout.splitlines():
        if line.startswith("HDR,"):
            header = line.split(",")[1:]
        elif line.startswith("E,"):
            rec = dict(zip(header, line.split(",")[1:]))
            for k in rec:
                if k not in ("cls", "src", "dst", "kind"):
                    rec[k] = int(rec[k])
            rows.append(rec)

    etale = [r for r in rows if r["kind"] == "etale"]
    print(f"\nTotal directed p-isogeny edges found: {len(rows)} ({len(etale)} étale)")
    if not rows:
        return
    print("Min error digits (s2/log, G/R/K):",
          min(r["err_sl"] for r in rows), min(r["err_GRK"] for r in rows))
    print("Étale by (r, p):", Counter((r["r"], r["p"]) for r in etale))
    print("Étale by (r, p, a, if_s->if_d):",
          Counter((r["r"], r["p"], r["a"], f"{r['if_s']}->{r['if_d']}") for r in etale))
    print("Étale src local_tor:", Counter(r["lt_s"] for r in etale))

    print("\n=== ALL p >= 5 OR r >= 3 étale edges ===")
    for r in etale:
        if r["p"] >= 5 or r["r"] >= 3:
            print(
                f"  {r['src']}->{r['dst']} p={r['p']} r={r['r']} rat={r['rat_ker']} d_inf={r['d_inf']} "
                f"a={r['a']} tors=({r['tors_s']},{r['tors_d']}) tam=({r['tam_s']},{r['tam_d']}) sha=({r['sha_s']},{r['sha_d']}) "
                f"ig=({r['ig_s']}->{r['ig_d']}) if=({r['if_s']}->{r['if_d']}) lt=({r['lt_s']},{r['lt_d']}) "
                f"vG=({r['vG_s']},{r['vG_d']}) vR=({r['vR_s']},{r['vR_d']}) vK=({r['vK_s']},{r['vK_d']})"
            )

    print("\n=== ALL iota_full drops (1 -> 0) OR iota_gen drops (1 -> 0) ===")
    for r in etale:
        if r["if_d"] == 0 or r["ig_d"] == 0:
            print(
                f"  {r['src']}->{r['dst']} p={r['p']} r={r['r']} rat={r['rat_ker']} d_inf={r['d_inf']} "
                f"a={r['a']} tors=({r['tors_s']},{r['tors_d']}) tam=({r['tam_s']},{r['tam_d']}) sha=({r['sha_s']},{r['sha_d']}) "
                f"ig=({r['ig_s']}->{r['ig_d']}) if=({r['if_s']}->{r['if_d']}) lt=({r['lt_s']},{r['lt_d']}) "
                f"vG=({r['vG_s']},{r['vG_d']}) vR=({r['vR_s']},{r['vR_d']}) vK=({r['vK_s']},{r['vK_d']})"
            )

    print("\n=== CHECK: any iota_full == 0 on target with p | Tam(dst)? ===")
    for r in etale:
        if r["if_d"] == 0 and (r["tam_d"] % r["p"] == 0):
            print(f"  HIT: {r['src']}->{r['dst']} p={r['p']} r={r['r']} tam_d={r['tam_d']} vG_d={r['vG_d']} vR_d={r['vR_d']} vK_d={r['vK_d']}")

    print("\n=== CHECK: any MIXED-INDEX iota drop (r>=2, 0 < a < r, if_s=1, if_d=0)? ===")
    for r in etale:
        if r["r"] >= 2 and 0 < r["a"] < r["r"] and r["if_d"] == 0:
            print(f"  MIXED DROP HIT: {r['src']}->{r['dst']} p={r['p']} r={r['r']} a={r['a']} tam=({r['tam_s']},{r['tam_d']}) vR=({r['vR_s']},{r['vR_d']}) vK=({r['vK_s']},{r['vK_d']})")

    print("\n=== CHECK: any a == 0 with p \\nmid Tam(src) AND p \\nmid Tam(dst)? ===")
    for r in etale:
        if r["a"] == 0 and r["tam_mask"] == 0:
            print(f"  DOUBLE-GOOD a=0: {r['src']}->{r['dst']} p={r['p']} r={r['r']} rat={r['rat_ker']} d_inf={r['d_inf']} tam=({r['tam_s']},{r['tam_d']}) vR=({r['vR_s']},{r['vR_d']}) vK=({r['vK_s']},{r['vK_d']})")


if __name__ == "__main__":
    main()
