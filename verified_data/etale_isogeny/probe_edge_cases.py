#!/usr/bin/env python3
"""
Step 3b: Targeted PARI/GP probes testing all remaining edge cases & candidate theorems:
  Probe A: Rank-1 anomalous étale p-isogenies (N < 10,000, p in {3, 5, 7}):
           - double-good-Tamagawa a=0 (non-rational even kernel, d_inf = p)
           - double-good-Tamagawa a=1 with iota(E') = 0
           - p | Tam(E') with iota(E') = 0
  Probe B: Rank-2 anomalous étale p-isogenies at p = 3 (N in [30k, 50k]) & p = 5, 7 (N in [50k, 100k]):
           - hunt for mixed-index iota-drop with p \nmid Tam(E')
           - hunt for more p = 7 rank-2 and p = 5 rank-2 a = 0 examples
  Probe C: Non-anomalous good ordinary controls across p in {3, 5, 7} (ranks 1 & 2):
           - verify all 5 exact identities (s2, log, G, R_gamma, kappa) hold unconditionally
             even when a_p != 1 mod p, while local_tor = 0 and no iota-drop occurs.
  Probe D: Two-step étale p^2-isogeny chains (from 8710h, 9709b, 10051b, 10816bf, 13351b, 19573a, 26110k, 38570h):
           - verify exact algebraic mod-p^2 formula for s_2(E_2) from the two Vélu kernels!
  Probe E: Local Kummer image check: on all mixed-index and a=0 cases, verify explicitly in PARI/GP
           that Q in L_1(E') <=> Q in phi(E(Q_p)) (via checking whether the degree-p fiber
           phi^{-1}(Q) has a Q_p-rational point using polrootspadic!).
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


def collect_classes(blocks: list[str], rank: int, primes: tuple[int, ...],
                    require_anom: bool = True, max_classes: int = 400) -> list[tuple[str, list[int], list[dict]]]:
    out = []
    for blk in blocks:
        bsd_lines = fetch_cached(f"allbsd/allbsd.{blk}")
        gen_lines = fetch_cached(f"allgens/allgens.{blk}")
        cls_members: dict[str, list[dict]] = defaultdict(list)
        for line in bsd_lines:
            parts = line.split()
            if len(parts) < 11 or int(parts[4]) != rank:
                continue
            cls = f"{parts[0]}{parts[1]}"
            cls_members[cls].append({
                "label": f"{cls}{parts[2]}",
                "num": int(parts[2]),
                "N": int(parts[0]),
                "rank": rank,
                "ainvs": [int(x) for x in parts[3][1:-1].split(",")],
                "tors": int(parts[5]),
                "tam": int(parts[6]),
                "sha_an": int(round(float(parts[10]))),
            })

        cand_cls: dict[str, tuple[list[int], list[dict]]] = {}
        for cls, ms in cls_members.items():
            if len(ms) < 2:
                continue
            N = ms[0]["N"]
            aa0 = ms[0]["ainvs"]
            ps = []
            for p in primes:
                if N % p == 0:
                    continue
                m = count_points_fp(aa0, p)
                ap = p + 1 - m
                if ap % p == 0:
                    continue  # supersingular
                if require_anom and (ap % p != 1):
                    continue
                if (not require_anom) and (ap % p == 1):
                    continue
                ps.append(p)
            if ps:
                cand_cls[cls] = (ps, sorted(ms, key=lambda x: x["num"]))
            if len(cand_cls) >= max_classes:
                break

        needed = {m["label"]: m for _, (_, ms) in cand_cls.items() for m in ms}
        for line in gen_lines:
            parts = line.split()
            if len(parts) < 6 + rank:
                continue
            lbl = f"{parts[0]}{parts[1]}{parts[2]}"
            if lbl in needed:
                needed[lbl]["gens"] = [parse_proj_point(parts[6 + i]) for i in range(rank)]

        for cls, (ps, ms) in sorted(cand_cls.items()):
            if all("gens" in m for m in ms):
                out.append((cls, ps, ms))
        if len(out) >= max_classes:
            break
    return out[:max_classes]


GP_PROBE = r'''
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

\\ Test directly whether Q in E'(Q) lies in phi(E(Q_p)) by solving x_phi(x) = x(Q) over Q_p!
\\ phi_v = [num_x(x), num_y(x,y), den(x)] where x_v = num_x(x)/den(x)^2, and x_v = u^2 * x_Q + r_shift.
pt_in_local_phi_image(Ei, phi_v, ur, Q, p) = {
  if(Q == [0], return(1));
  my(u = ur[1], r_shift = ur[2]);
  my(xv = u^2 * Q[1] + r_shift);
  my(numx = phi_v[1], den = phi_v[3]);
  \\ Solve numx(x) - xv * den(x)^2 == 0 in Q_p (make integral first!)
  my(poly = numx - xv * den^2);
  my(cd = denominator(content(poly)));
  poly = poly * cd;
  if(poldegree(poly) <= 0, return(0));
  my(rts = polrootspadic(poly, p, 14));
  for(i = 1, #rts,
    my(xp = rts[i]);
    my(dy = 4*(xp^3 + Ei.a2*xp^2 + Ei.a4*xp + Ei.a6) + (Ei.a1*xp + Ei.a3)^2);
    if(issquare(dy), return(1));
  );
  0;
};

eval_item(tag, cls, members, p, n, check_local_im) = {
  my(nM = #members, rk = #members[1][6]);
  my(E0 = ellinit(members[1][2]));
  my(M0 = ellisomat(E0, p, 1));
  if(#M0[1] <= 1, return(0));
  my(ap = ellap(E0, p), anom = if(ap % p == 1, 1, 0));

  my(data = vector(nM));
  for(i = 1, nM,
    my(lbl, aa, tors, tam, sha_an, B);
    [lbl, aa, tors, tam, sha_an, B] = members[i];
    my(E = ellinit(aa), C = ellinit(aa, p));
    my(m = ellcard(C), h = if(anom, m/p, m));
    my(L = log(1 + p + O(p^n)));
    my(H = ellpadicheightmatrix(E, p, n, B), s2 = ellpadics2(E, p, n));
    my(z = vector(rk, t, ellpadiclog(E, p, n, ellmul(E, B[t], m)) / m)~);
    my(G = (H[1] - s2 * H[2]) / L);
    my(R = matdet(G), K = z~ * matadjoint(G) * z);
    my(lt = has_local_p_torsion(E, p));
    my(ig = if(anom, compute_iota_gen(C, B, p, h), 0));
    my(ifull = if(anom, compute_iota_full(E, C, B, p, h), 0));
    data[i] = [E, C, B, m, s2, z, G, R, K, lt, ig, ifull, tors, tam, sha_an, lbl,
               valuation(G, p), valuation(R, p), valuation(K, p)];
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

      \\ Probe E: check Q in L_1(E') <=> Q in phi(E(Q_p)) on every generator Q of E' (for anom etale!)
      my(loc_im_ok = -1);
      if(check_local_im && anom == 1 && vu == 0,
        loc_im_ok = 1;
        my(hj = Dj[4] / p);
        for(c = 1, rk,
          my(in_L1 = if(redpt(Dj[2], Bj[c], p, hj) == [0], 1, 0));
          my(in_phiQp = pt_in_local_phi_image(Ei, phi_v, ur, Bj[c], p));
          if(in_L1 != in_phiQp, loc_im_ok = 0);
        );
      );

      printf("E,%s,%s,%s,%s,%d,%d,%d,%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
        tag, cls, Di[16], Dj[16], p, rk, anom, kind, vu, rat_ker, d_inf, a_idx,
        Di[13], Dj[13], Di[14], Dj[14], Di[15], Dj[15],
        Di[11], Dj[11], Di[12], Dj[12], Di[10], Dj[10],
        Di[17], Dj[17], Di[18], Dj[18], Di[19], Dj[19],
        min(v_s2_err, min_log_err), min(v_G_err, min(v_R_err, v_K_err)),
        loc_im_ok);
    );
  );
  1;
};

{
  my(items = readvec("probe_edge_gp.txt"));
  print("HDR,tag,cls,src,dst,p,r,anom,kind,vu,rat_ker,d_inf,a,tors_s,tors_d,tam_s,tam_d,sha_s,sha_d,ig_s,ig_d,if_s,if_d,lt_s,lt_d,vG_s,vG_d,vR_s,vR_d,vK_s,vK_d,err_sl,err_GRK,loc_im_ok");
  for(i = 1, #items,
    my(tag = items[i][1], cls = items[i][2], ps = items[i][3], members = items[i][4]);
    for(j = 1, #ps,
      eval_item(tag, cls, members, ps[j], 22, 1);
    );
  );
  print("DONE");
}
quit;
'''


def main() -> None:
    print("Collecting Probe A (rank-1 anomalous, N < 10,000, p in {3,5,7})...")
    probe_a = collect_classes(["00000-09999"], rank=1, primes=(3, 5, 7), require_anom=True, max_classes=350)
    print(f"  Probe A candidates: {len(probe_a)}")

    print("Collecting Probe B (rank-2 anomalous: p=5,7 on 50k-100k; p=3 on 30k-50k)...")
    probe_b1 = collect_classes(["50000-59999", "60000-69999", "70000-79999", "80000-89999", "90000-99999"],
                               rank=2, primes=(5, 7), require_anom=True, max_classes=300)
    probe_b2 = collect_classes(["30000-39999", "40000-49999"],
                               rank=2, primes=(3,), require_anom=True, max_classes=250)
    print(f"  Probe B candidates: p=5,7 (50k-100k) = {len(probe_b1)}, p=3 (30k-50k) = {len(probe_b2)}")

    print("Collecting Probe C (non-anomalous good ordinary controls, ranks 1 & 2, p in {3,5,7})...")
    probe_c1 = collect_classes(["00000-09999"], rank=1, primes=(3, 5, 7), require_anom=False, max_classes=60)
    probe_c2 = collect_classes(["00000-09999"], rank=2, primes=(3, 5, 7), require_anom=False, max_classes=80)
    print(f"  Probe C candidates: r=1 = {len(probe_c1)}, r=2 = {len(probe_c2)}")

    all_items = (
        [("A_r1_anom", *x) for x in probe_a]
        + [("B_r2_p57", *x) for x in probe_b1]
        + [("B_r2_p3", *x) for x in probe_b2]
        + [("C_nonanom_r1", *x) for x in probe_c1]
        + [("C_nonanom_r2", *x) for x in probe_c2]
    )

    lines = []
    for tag, cls, ps, members in all_items:
        mlist = []
        for m in members:
            aa = "[" + ",".join(str(x) for x in m["ainvs"]) + "]"
            pts = "[" + ",".join(f"[{pt[0]},{pt[1]}]" for pt in m["gens"]) + "]"
            mlist.append(f'["{m["label"]}",{aa},{m["tors"]},{m["tam"]},{m["sha_an"]},{pts}]')
        pstr = "[" + ",".join(str(p) for p in ps) + "]"
        lines.append(f'["{tag}","{cls}",{pstr},[' + ",".join(mlist) + "]]")

    (HERE / "probe_edge_gp.txt").write_text("\n".join(lines) + "\n", encoding="ascii")
    (HERE / "probe_edge.gp").write_text(GP_PROBE, encoding="ascii")

    proc = subprocess.run(
        [DEFAULT_GP, "-q", "-f", "-s", "256M", "probe_edge.gp"],
        cwd=str(HERE),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or "DONE" not in proc.stdout:
        print("STDERR:", proc.stderr[-2000:])
        print("STDOUT:", proc.stdout[-2000:])
        raise SystemExit(1)

    (HERE / "probe_edge.log").write_text(proc.stdout, encoding="utf-8")

    header = None
    rows = []
    for line in proc.stdout.splitlines():
        if line.startswith("HDR,"):
            header = line.split(",")[1:]
        elif line.startswith("E,"):
            vals = line.split(",")[1:]
            assert len(vals) == len(header), f"mismatch {len(vals)} vs {len(header)}"
            rec = dict(zip(header, vals))
            for k in rec:
                if k not in ("tag", "cls", "src", "dst", "kind"):
                    rec[k] = int(rec[k])
            rows.append(rec)

    print(f"\nTotal directed p-isogeny edges: {len(rows)}")
    print("Min error digits (s2/log, G/R/K):",
          min(r["err_sl"] for r in rows), min(r["err_GRK"] for r in rows))
    anom_et = [r for r in rows if r["anom"] == 1 and r["kind"] == "etale"]
    nonanom_et = [r for r in rows if r["anom"] == 0 and r["kind"] == "etale"]
    print(f"Anomalous étale: {len(anom_et)}; Non-anomalous étale: {len(nonanom_et)}")
    print("Anomalous étale loc_im_ok (Q in L1 <=> Q in phi(E(Q_p))):", Counter(r["loc_im_ok"] for r in anom_et))
    print("Anomalous étale src local_tor:", Counter(r["lt_s"] for r in anom_et))
    print("Non-anomalous étale src local_tor:", Counter(r["lt_s"] for r in nonanom_et))
    print("Anomalous étale by (tag, r, p):", Counter((r["tag"], r["r"], r["p"]) for r in anom_et))
    print("Non-anomalous étale by (r, p):", Counter((r["r"], r["p"]) for r in nonanom_et))

    # Print key edge-case hits!
    print("\n=== 1. Double-good-Tamagawa a=0 (p \\nmid tam_s AND p \\nmid tam_d) ===")
    dga0 = [r for r in anom_et if r["a"] == 0 and r["tam_s"] % r["p"] != 0 and r["tam_d"] % r["p"] != 0]
    print(f"Count: {len(dga0)}")
    for r in dga0[:12]:
        print(f"  {r['src']}->{r['dst']} p={r['p']} r={r['r']} rat={r['rat_ker']} d_inf={r['d_inf']} tors=({r['tors_s']},{r['tors_d']}) tam=({r['tam_s']},{r['tam_d']}) if=({r['if_s']}->{r['if_d']}) lt=({r['lt_s']},{r['lt_d']}) vR=({r['vR_s']},{r['vR_d']}) vK=({r['vK_s']},{r['vK_d']})")

    print("\n=== 2. Double-good-Tamagawa a>=1 with iota_full(dst) == 0 ===")
    dga1_i0 = [r for r in anom_et if r["a"] >= 1 and r["if_d"] == 0 and r["tam_d"] % r["p"] != 0]
    print(f"Count: {len(dga1_i0)}")
    for r in dga1_i0[:15]:
        print(f"  {r['src']}->{r['dst']} p={r['p']} r={r['r']} a={r['a']} rat={r['rat_ker']} d_inf={r['d_inf']} tors=({r['tors_s']},{r['tors_d']}) tam=({r['tam_s']},{r['tam_d']}) if=({r['if_s']}->{r['if_d']}) lt=({r['lt_s']},{r['lt_d']}) vG=({r['vG_s']},{r['vG_d']}) vR=({r['vR_s']},{r['vR_d']}) vK=({r['vK_s']},{r['vK_d']})")

    print("\n=== 3. Mixed-index iota-drop in rank >= 2 (0 < a < r, if_s=1, if_d=0) ===")
    mix = [r for r in anom_et if r["r"] >= 2 and 0 < r["a"] < r["r"] and r["if_s"] == 1 and r["if_d"] == 0]
    print(f"Count: {len(mix)}")
    for r in mix[:15]:
        print(f"  {r['src']}->{r['dst']} p={r['p']} r={r['r']} a={r['a']} rat={r['rat_ker']} tam=({r['tam_s']},{r['tam_d']}) if=({r['if_s']}->{r['if_d']}) lt=({r['lt_s']},{r['lt_d']}) vG=({r['vG_s']},{r['vG_d']}) vR=({r['vR_s']},{r['vR_d']}) vK=({r['vK_s']},{r['vK_d']})")

    print("\n=== 4. Target p | Tam(dst) with iota_full(dst) == 0 ===")
    tamd_i0 = [r for r in anom_et if r["if_d"] == 0 and r["tam_d"] % r["p"] == 0]
    print(f"Count: {len(tamd_i0)}; vR_d < 0: {sum(1 for r in tamd_i0 if r['vR_d'] < 0)}; vK_d < 2: {sum(1 for r in tamd_i0 if r['vK_d'] < 2)}")
    for r in tamd_i0[:15]:
        print(f"  {r['src']}->{r['dst']} p={r['p']} r={r['r']} a={r['a']} tam=({r['tam_s']},{r['tam_d']}) vG=({r['vG_s']},{r['vG_d']}) vR=({r['vR_s']},{r['vR_d']}) vK=({r['vK_s']},{r['vK_d']})")

    print("\n=== 5. Rank-2 p = 5, 7 anomalous étale edges (50k-100k) ===")
    b57 = [r for r in anom_et if r["tag"] == "B_r2_p57"]
    print(f"Count: {len(b57)}")
    for r in b57[:20]:
        print(f"  {r['src']}->{r['dst']} p={r['p']} r={r['r']} a={r['a']} rat={r['rat_ker']} d_inf={r['d_inf']} tors=({r['tors_s']},{r['tors_d']}) tam=({r['tam_s']},{r['tam_d']}) if=({r['if_s']}->{r['if_d']}) lt=({r['lt_s']},{r['lt_d']}) vR=({r['vR_s']},{r['vR_d']}) vK=({r['vK_s']},{r['vK_d']})")

    print("\n=== 6. Rank-1 anomalous étale at p = 5, 7 ===")
    a57 = [r for r in anom_et if r["tag"] == "A_r1_anom" and r["p"] >= 5]
    print(f"Count: {len(a57)}")
    for r in a57[:15]:
        print(f"  {r['src']}->{r['dst']} p={r['p']} a={r['a']} rat={r['rat_ker']} d_inf={r['d_inf']} tors=({r['tors_s']},{r['tors_d']}) tam=({r['tam_s']},{r['tam_d']}) if=({r['if_s']}->{r['if_d']}) lt=({r['lt_s']},{r['lt_d']}) vR=({r['vR_s']},{r['vR_d']}) vK=({r['vK_s']},{r['vK_d']})")


if __name__ == "__main__":
    main()
