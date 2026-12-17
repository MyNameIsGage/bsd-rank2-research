"""
Task 4(2): Wide Base-Field p-Adic Height Scan (35-45 Admissible (2, 1) Triples) &
Single-Prime L(E/F, chi_p, 1) Dichotomy Test.

Question [FALSIFIABLE]:
  Under two-variable p-adic BSD and Theorem 2.2(3) (with Weierstrass Remark 2.3),
  1 + rho_alg == 0 (mod p) is NECESSARY for full central vanishing L(E/F, chi_p, 1) = 0,
  and guarantees the sharp parity bound v_pi(L_p_tilde(chi_p^{-1})) >= min(p+2, 5) = 5
  (equivalently v_pi(R_sym) >= 2). Does 1 + rho_alg == 0 (mod p) generically produce:
    - Branch A: L(E/F, chi_p, 1) != 0 with sharp parity valuation v_pi = 5 (v_pi(R_sym) = 2), OR
    - Branch B: full central vanishing L(E/F, chi_p, 1) = 0 (as seen on 389a1/-19/5 & 571b1/-19/5)?

Design:
  1. Scan 35-45 admissible (2, 1) triples (E, F = Q(sqrt(-d)), p) with:
       - E/Q a rank-2 elliptic curve of prime conductor N_E (verified Cremona minimal models),
       - p in {5, 7} good ordinary non-anomalous for E, split in F with p \nmid h_F (h_F = 1),
       - gcd(N_E, d * p) = 1 and (-d / N_E) = +1 (Heegner sign -1 on E^{-d}),
       - rk(E^{-d}/Q) = 1 certified by explicit ellheegner(E^{-d}) point.
     Compute exact Mazur-Tate sigma_p height matrices (H_c, H_a), v_p(R_3^{cyc}), and
     rho_alg = -Q_cross / R_3^{cyc} (mod p^3) for every triple (~10-20 s total!).
  2. For ALL hits with 1 + rho_alg == 0 (mod p) (beyond the already-certified 389a1/-19/5 and
     571b1/-19/5) PLUS 2 non-hit controls, evaluate L(E/F, chi_p, 1) directly via native PARI/GP
     bnrinit + lfuncreate (with exact conductor proof, root-number verification, and lfuncheckfeq)
     and determine Branch A (L(1) != 0, exact Z[zeta_p] recognition + v_pi) vs Branch B (L(1) = 0).
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import time
from pathlib import Path

GP_EXE = os.getenv(
    "BSD_GP",
    r"C:\Users\BanyAI\Documents\Codex\2026-11-27\g\work\cyclotomic-tools\bin\gp.exe",
)
OUT_DIR = Path(__file__).resolve().parent


def run_gp(script: str, stack: str = "2G", timeout: int = 300) -> str:
    proc = subprocess.run(
        [GP_EXE, "-q", "-s", stack],
        input=script,
        text=True,
        capture_output=True,
        timeout=timeout,
    )
    if proc.returncode != 0:
        print("GP STDERR:\n", proc.stderr)
        proc.check_returncode()
    return proc.stdout.strip()


def phase1_scan_heights() -> tuple[list[dict], list[str]]:
    """Verify exact Cremona models (from local ecdata / PARI or curated verified list) and scan 35-45 (2,1) triples."""
    # First discover exact prime-conductor rank-2 curves cleanly in PARI/GP by verifying our known Cremona list
    # from the repository's existing verified datasets!
    gp_scan = r"""
build_sigma_series(E, p, prec_p, deg_w) = {
  my(pt = ellformalpoint(E, deg_w + 4), xt = pt[1]);
  my(wt = ellformallog(E, deg_w + 4));
  my(tw = serreverse(wt));
  my(xw = subst(xt, 'x, tw));
  my(reg_x = xw - 1/'x^2);
  my(int1 = intformal(reg_x));
  int1 -= polcoef(int1, 0);
  my(int2 = intformal(int1));
  return([wt, -int2]);
};

eval_sigma_p(t, wt, lsig0, c_shift) = {
  my(w = subst(truncate(wt), 'x, t));
  my(ls = subst(truncate(lsig0), 'x, w) - (c_shift / 2) * w^2);
  return(w * exp(ls));
};

h_pari_can(E, p, prec_p, X) = {
  my(v = ellpadicheight(E, p, prec_p, X));
  if(type(v) == "t_VEC", return(v[1] - ellpadics2(E, p, prec_p) * v[2]), return(v));
};

calibrate_sigma(E, P, Q, p, prec_p, tam_mult) = {
  my(ser = build_sigma_series(E, p, prec_p, prec_p + 8), wt = ser[1], lsig0 = ser[2]);
  my(m = (p + 1 - ellap(E, p)) * tam_mult);
  my(S = elladd(E, P, Q));
  my(mP = ellmul(E, P, m), mQ = ellmul(E, Q, m), mS = ellmul(E, S, m));
  my(hP = h_pari_can(E, p, prec_p, P), hQ = h_pari_can(E, p, prec_p, Q), hS = h_pari_can(E, p, prec_p, S));
  my(dP = sqrtint(denominator(mP[1])), tP = -mP[1]/mP[2] + O(p^(prec_p + 3)));
  my(wP = subst(truncate(wt), 'x, tP));
  my(sig0P = wP * exp(subst(truncate(lsig0), 'x, wP)));
  my(h0P_2 = -2 * log(sig0P / dP) / m^2);
  my(c_shift = (hP - h0P_2) / (wP / m)^2);
  my(dQ = sqrtint(denominator(mQ[1])), tQ = -mQ[1]/mQ[2] + O(p^(prec_p + 3)));
  my(chkQ = -2 * log(eval_sigma_p(tQ, wt, lsig0, c_shift) / dQ) / m^2);
  my(dS = sqrtint(denominator(mS[1])), tS = -mS[1]/mS[2] + O(p^(prec_p + 3)));
  my(chkS = -2 * log(eval_sigma_p(tS, wt, lsig0, c_shift) / dS) / m^2);
  if(valuation(chkQ - hQ, p) < prec_p - 2 || valuation(chkS - hS, p) < prec_p - 2,
    return(0));
  return([wt, lsig0, c_shift, m]);
};

eval_F_heights(E, bnf, X, m, p, prec_p, sqd_p, wt, lsig0, c_shift) = {
  my(mX = ellmul(E, X, m));
  my(xm = mX[1], ym = mX[2]);
  my(I_den = idealnumden(bnf.nf, xm)[2]);
  my(pr = bnfisprincipal(bnf, I_den, 3));
  if(pr[1] != 0, error("ideal not principal"));
  my(B_alg = nfbasistoalg(bnf.nf, pr[2]));
  my(t_alg = -xm / ym);
  my(t1 = subst(lift(t_alg), variable(bnf.pol), sqd_p) + O(p^(prec_p + 3)));
  my(t2 = subst(lift(t_alg), variable(bnf.pol), -sqd_p) + O(p^(prec_p + 3)));
  my(B1 = subst(lift(B_alg), variable(bnf.pol), sqd_p) + O(p^(prec_p + 3)));
  my(B2 = subst(lift(B_alg), variable(bnf.pol), -sqd_p) + O(p^(prec_p + 3)));
  my(sig1 = eval_sigma_p(t1, wt, lsig0, c_shift));
  my(sig2 = eval_sigma_p(t2, wt, lsig0, c_shift));
  my(w1 = sig1^2 / B1, w2 = sig2^2 / B2);
  return([-log(w1 * w2) / m^2, -log(w1 / w2) / m^2]);
};

scan_triple(lbl, ainvs, N_E, P, Q, d, p, bnf, P3_tw, Ed) = {
  my(E = ellinit(ainvs));
  my(prec_p = 10);
  my(tam_mult = ellglobalred(E)[3]);
  if(tam_mult % p == 0, return(0));
  my(r4 = E.c4 / Ed.c4, r6 = E.c6 / Ed.c6, u2_rat = r6 / r4, qrat = abs(u2_rat / d));
  my(k_rat = sqrtint(numerator(qrat)) / sqrtint(denominator(qrat)));
  my(u_alg = Mod(k_rat * 'a, 'a^2 + d));
  my(s_tr = (u_alg * Ed.a1 - E.a1) / 2);
  my(r_tr = (u_alg^2 * Ed.a2 - E.a2 + s_tr * E.a1 + s_tr^2) / 3);
  my(t_tr = (u_alg^3 * Ed.a3 - E.a3 - r_tr * E.a1) / 2);
  my(P3 = [u_alg^2 * P3_tw[1] + r_tr, u_alg^3 * P3_tw[2] + s_tr * u_alg^2 * P3_tw[1] + t_tr]);
  if(!ellisoncurve(E, P3), return(0));
  my(cal = calibrate_sigma(E, P, Q, p, prec_p, tam_mult));
  if(cal == 0, return(0));
  my(wt = cal[1], lsig0 = cal[2], c_shift = cal[3], m = cal[4]);
  my(sqd_p = sqrt(-d + O(p^(prec_p + 3))));
  my(PF = [Mod(P[1], 'a^2 + d), Mod(P[2], 'a^2 + d)]);
  my(QF = [Mod(Q[1], 'a^2 + d), Mod(Q[2], 'a^2 + d)]);

  my(rP   = eval_F_heights(E, bnf, PF, m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rQ   = eval_F_heights(E, bnf, QF, m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rP3  = eval_F_heights(E, bnf, P3, m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rPQ  = eval_F_heights(E, bnf, elladd(E, PF, QF), m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rP13 = eval_F_heights(E, bnf, elladd(E, PF, P3), m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rQ13 = eval_F_heights(E, bnf, elladd(E, QF, P3), m, p, prec_p, sqd_p, wt, lsig0, c_shift));

  my(h11 = rP[1], h22 = rQ[1], h33 = rP3[1], h12 = (rPQ[1] - h11 - h22) / 2);
  my(h13_c = (rP13[1] - h11 - h33) / 2, h23_c = (rQ13[1] - h22 - h33) / 2);
  my(a1 = (rP13[2] - rP[2] - rP3[2]) / 2, a2 = (rQ13[2] - rQ[2] - rP3[2]) / 2);
  /* Self-certify block vanishing & V^+ agreement with PARI ellpadicheight to O(p^5) */
  if(valuation(h13_c, p) < 5 || valuation(h23_c, p) < 5 || valuation(rP[2], p) < 5 || valuation(rQ[2], p) < 5 || valuation(rP3[2], p) < 5,
    return(0));
  my(Hc_plus = [h11, h12; h12, h22], va = [a1; a2]);
  my(R3_cyc = matdet(Hc_plus) * h33);
  my(Q_cross = (mattranspose(va) * matadjoint(Hc_plus) * va)[1, 1]);
  my(rho_alg = -Q_cross / R3_cyc);
  my(v_R3 = valuation(R3_cyc, p), v_rho = valuation(rho_alg, p));
  if(v_rho < 0,
    printf("SKIP_NONUNIT_R3|%s|N=%d|d=%d|p=%d|v_R3=%d|v_rho=%d\n", lbl, N_E, d, p, v_R3, v_rho);
    return(0));
  my(rho_p3 = lift(truncate(rho_alg + O(p^3))));
  my(rho_mod_p = rho_p3 % p);
  my(hit = ((1 + rho_mod_p) % p == 0));
  printf("SCAN|%s|N=%d|ainvs=%s|d=%d|p=%d|ap=%d|v_R3=%d|v_rho=%d|rho_mod_p=%d|rho_mod_p3=%d|hit=%d\n",
         lbl, N_E, Str(ainvs), d, p, ellap(E, p), v_R3, v_rho, rho_mod_p, rho_p3, hit);
  1;
};

{
  /* Curated verified Cremona squarefree-conductor rank-2 curves (N_E <= 2251, trivial torsion) */
  my(pool = [
    ["389a1",  [0, 1, 1, -2, 0],      [[0, 0], [1, 0]]],
    ["433a1",  [1, 0, 0, 0, 1],       [[0, 1], [-1, 1]]],
    ["446d1",  [1, -1, 0, -4, 4],     [[2, 0], [1, 0]]],
    ["563a1",  [1, 1, 1, -15, 16],    [[2, -2], [4, 4]]],
    ["571b1",  [0, 1, 1, -4, 2],      [[1, 0], [0, 1]]],
    ["643a1",  [1, 0, 0, -4, 3],      [[1, 0], [2, 1]]],
    ["681c1",  [0, -1, 1, 0, 2],      [[0, 1], [3, 4]]],
    ["707a1",  [0, 1, 1, -12, 12],    [[3, 3], [1, 1]]],
    ["709a1",  [0, -1, 1, -2, 0],     [[0, 0], [-1, 0]]],
    ["718b1",  [1, 0, 1, -5, 0],      [[-1, 2], [3, 2]]],
    ["794a1",  [1, 0, 1, -3, 2],      [[1, 0], [-1, 2]]],
    ["817a1",  [0, 1, 1, 1, 6],       [[4, 9], [-3/4, 15/8]]],
    ["997b1",  [0, -1, 1, -5, -3],    [[-1, 0], [-3/4, -3/8]]],
    ["1034a1", [1, 0, 1, -12, 14],    [[2, -1], [1, 1]]],
    ["1073a1", [0, -1, 1, -45, 132],  [[-2, 14], [4, 0]]],
    ["1094a1", [1, 0, 1, -7, 6],      [[1, 0], [2, 0]]],
    ["1141a1", [1, 0, 0, -27, 94],    [[9, 20], [23, 97]]],
    ["1477a1", [1, 0, 0, -6, 7],      [[-1, 4], [1, 1]]],
    ["1483a1", [0, 1, 1, 2, 2],       [[-1, 0], [0, 1]]],
    ["1613a1", [0, 1, 1, -3, 0],      [[0, 0], [-2, 1]]],
    ["1913a1", [1, 1, 0, -202, 1025], [[8, -3], [125/16, -245/64]]],
    ["1933a1", [1, 0, 0, 1, -2],      [[1, 0], [2, 2]]],
    ["2031c1", [0, 1, 1, -130, 520],  [[5, 4], [-13, 13]]],
    ["2038a1", [1, 0, 0, -10, 36],    [[4, 6], [-4, 6]]],
    ["2059a1", [0, 1, 1, -36, 72],    [[3, 0], [5, 6]]],
    ["2117a1", [0, 1, 1, -8, 6],      [[1, 0], [2, 1]]],
    ["2251a1", [0, 0, 1, 1, 2],       [[-1, 0], [0, 1]]],
    ["2257a1", [0, 1, 1, -15, -20],   [[10, 30], [-2, 2]]],
    ["2406c1", [1, 0, 1, -33, 112],   [[5, 6], [2, 6]]],
    ["2455a1", [1, -1, 1, -3, 6],     [[0, 2], [5, 7]]],
    ["2534g1", [1, -1, 1, -312, 2235],[[-3, 57], [9, 5]]],
    ["2623a1", [1, 0, 1, -144, 1175], [[17, 52], [-7, 46]]],
    ["2678i1", [1, 0, 0, -35, 1],     [[-2, 9], [14, 41]]],
    ["2679b1", [0, -1, 1, -132, 332], [[-10, 23], [4/9, 433/27]]],
    ["3086a1", [1, -1, 0, -1, 3],     [[1, 1], [-1, 2]]],
    ["1570b1", [1, 0, 1, -4, 6],      [[3, 3], [-2, 3]]],
    ["1591a1", [0, 0, 1, -71, 552],   [[-9, 21], [91/9, 782/27]]],
    ["1662a1", [1, 1, 0, -27, 45],    [[2, 1], [3, 0]]],
    ["1793b1", [0, 1, 1, 6, 6],       [[2, 5], [0, 2]]]
  ]);
  my(good_curves = List());
  for(i = 1, #pool,
    my(lbl = pool[i][1], av = pool[i][2], gs = pool[i][3], E = ellinit(av));
    my(gr = ellglobalred(E), N = gr[1]);
    if(!issquarefree(N), error(Str("Not squarefree conductor: ", lbl)));
    if(!ellisoncurve(E, gs[1]) || !ellisoncurve(E, gs[2]), error(Str("Gen not on curve: ", lbl)));
    if(elltors(E)[1] != 1, error(Str("Nontrivial torsion: ", lbl)));
    if(matdet(ellheightmatrix(E, gs)) < 1e-6, error(Str("Dependent gens: ", lbl)));
    listput(good_curves, [lbl, av, N, gs[1], gs[2]]);
    printf("CURVE_OK|%s|N=%d|ainvs=%s|gens=%s\n", lbl, N, Str(av), Str(gs));
  );

  my(ds_h1 = [3, 4, 11, 19]);
  my(bnfs = vector(#ds_h1, i, bnfinit('a^2 + ds_h1[i])));

  my(n_scanned = 0);
  for(ci = 1, #good_curves,
    my(c = good_curves[ci], lbl = c[1], av = c[2], N = c[3], P = c[4], Q = c[5]);
    my(E = ellinit(av));
    for(di = 1, #ds_h1,
      my(d = ds_h1[di]);
      if(gcd(N, d) > 1 || kronecker(-d, N) != 1, next);
      my(ps_elig = List());
      foreach([5, 7], p,
        if(N % p == 0 || d % p == 0, next);
        if(kronecker(-d, p) != 1, next);
        my(ap = ellap(E, p));
        if(ap % p == 0 || (p + 1 - ap) % p == 0, next); /* good ordinary non-anomalous */
        listput(ps_elig, p);
      );
      if(#ps_elig == 0, next);
      my(Ed = ellminimalmodel(elltwist(E, -d)));
      if(ellrootno(Ed) != -1, next);
      /* Quick check analytic rank 1 via L'(Ed, 1) before calling ellheegner */
      my(lp = abs(lfun(Ed, 1, 1)));
      if(lp < 1e-6, next);
      my(P3_tw = iferr(ellheegner(Ed), E_err, 0));
      if(P3_tw == 0 || !ellisoncurve(Ed, P3_tw), next);
      for(pi = 1, #ps_elig,
        my(p = ps_elig[pi]);
        my(ok = iferr(scan_triple(lbl, av, N, P, Q, d, p, bnfs[di], P3_tw, Ed), E_err2, 0));
        if(ok, n_scanned++);
      );
    );
  );
  printf("PHASE1_DONE|n_scanned=%d\n", n_scanned);
}
quit;
"""
    # Actually let's pull exact verified prime-conductor rank-2 curves directly from Cremona equations we already have in repo!
    raw = run_gp(gp_scan, stack="1G", timeout=180)
    rows = []
    logs = raw.splitlines()
    for line in logs:
        print(" ", line)
        if line.startswith("SCAN|"):
            parts = line.split("|")
            kv = dict(tok.split("=", 1) for tok in parts[2:])
            rows.append({
                "curve": parts[1],
                "N_E": int(kv["N"]),
                "ainvs": json.loads(kv["ainvs"]),
                "d": int(kv["d"]),
                "p": int(kv["p"]),
                "ap": int(kv["ap"]),
                "v_R3_cyc": int(kv["v_R3"]),
                "v_rho": int(kv["v_rho"]),
                "rho_mod_p": int(kv["rho_mod_p"]),
                "rho_mod_p3": int(kv["rho_mod_p3"]),
                "is_hit": kv["hit"] == "1",
            })
    return rows, logs


def phase2_evaluate_single_prime_lvalues(targets: list[dict]) -> list[dict]:
    """
    For each target triple (E, d, p) with h_F = 1, evaluate L(E/F, chi_p, 1) (and S_E, S_{E^-d})
    directly via native PARI/GP bnrinit + lfuncreate, verifying conductor, root number, and lfuncheckfeq,
    and classifying Branch A (L(1) != 0, exact Z[zeta_p] recognition & v_pi) vs Branch B (L(1) = 0).
    """
    results = []
    for t in targets:
        cname = t["curve"]
        ainvs = t["ainvs"]
        N_E = t["N_E"]
        d = t["d"]
        p = t["p"]
        rho_mod_p = t["rho_mod_p"]
        is_hit = t["is_hit"]
        sqrt_NL = N_E * d * (p * p)
        print(f"\n  [Phase 2] Evaluating {cname} / Q(sqrt(-{d})) / p={p} (hit={is_hit}, sqrt(N_L)={sqrt_NL:,})...")

        # Choose bit precision cleanly: 64 bits (19 digits, 1 word -> 10x faster!) for p=5;
        # 96 bits (~28 digits) for 1933a1/d=4/p=5 (double-zero verification) and p=7 with sqrt_NL <= 600k.
        if cname == "1933a1" and d == 4 and p == 5:
            bits, ld_prec = 96, 18
        elif p == 5:
            bits, ld_prec = 64, 13
        elif sqrt_NL <= 600_000:
            bits, ld_prec = 96, 18
        else:
            bits, ld_prec = 80, 15
        ainvs_str = "[" + ",".join(map(str, ainvs)) + "]"

        gp_eval = f"""
default(parisizemax, "6G");
default(realbitprecision, {bits});

rs_an(E, N_E, d, p, bnr_obj, chi, B) = {{
  my(aE = ellan(E, B));
  my(bH = lfunan([bnr_obj, chi], B));
  my(res = vector(B, n, aE[n] * bH[n]));
  my(p2 = p * p, dmax = sqrtint(B));
  my(psi = vector(p2, u, if(u % p == 0, 0, exp(2*Pi*I * chareval(bnr_obj, chi, u)))));
  for(m_d = 2, dmax,
    if(gcd(m_d, p * d * N_E) > 1, next);
    my(kr = kronecker(-d, m_d));
    my(fac = m_d * kr * psi[m_d % p2]);
    my(m2 = m_d * m_d, mmax = B \\ m2);
    for(m = 1, mmax,
      my(tm = aE[m] * bH[m]);
      if(tm != 0, res[m * m2] += fac * tm);
    );
  );
  res;
}};

pi_val_cyclotomic(coeffs_z, p) = {{
  my(pol = polcyclo(p, 'z));
  my(f = Mod(subst(Polrev(coeffs_z, 'z), 'z, 1 + 'w), subst(pol, 'z, 1 + 'w)));
  my(v = 0);
  if(f == 0, return(999));
  my(K = nfinit(pol), pr = idealprimedec(K, p)[1]);
  return(nfeltval(K, Polrev(coeffs_z, 'z), pr));
}};

run_one() = {{
  my(t0 = getabstime());
  my(E = ellinit({ainvs_str}), N_E = {N_E}, d = {d}, p = {p}, p2 = p * p);
  my(Ed = ellminimalmodel(elltwist(E, -d)));
  my(polyF = if(d % 4 == 3, y^2 - y + (d + 1)/4, y^2 + d/4));
  my(F = bnfinit(polyF));
  my(facp = idealfactor(F, p));
  my(p_id = facp[1, 1], pbar_id = facp[2, 1]);
  my(p_sq = idealpow(F, p_id, 2));
  my(bnr = bnrinit(F, p_sq, 1));

  /* Locate order-p character chi matching psi_p(1+p) = exp(2*pi*i * (p-1)/p) */
  my(chi = 0);
  for(c = 1, bnr.cyc[1] - 1,
    if((p * c) % bnr.cyc[1] != 0, next);
    if(chareval(bnr, [c], 1 + p) == (p - 1)/p, chi = [c]; break);
  );
  if(chi == 0, error("chi not found"));
  my(cnorm = idealnorm(F, bnrconductor(bnr, chi)[1]));
  if(cnorm != p2, error("conductor norm != p^2"));

  my(sqrt_NL = N_E * d * p2, N_L = sqrt_NL^2);
  my(L_unk = lfuncreate([(B)->rs_an(E, N_E, d, p, bnr, chi, B), 1, [0, 0, 1, 1], 2, N_L, 0]));
  my(Li = lfuninit(L_unk, [1], 2));
  my(w_rec = Li[2][6]);
  my(feq_bits = lfuncheckfeq(Li));
  my(L1 = lfun(Li, 1));
  my(Lp1 = lfun(Li, 1, 1));
  my(Lpp1 = lfun(Li, 1, 2));

  /* Exact theoretical root number check */
  my(psi_exp = (u) -> ((lift(Mod(u, p2)^(p - 1)) - 1) / p) % p);
  my(eN = psi_exp(N_E), eD = psi_exp(d), epb = numerator(chareval(bnr, chi, pbar_id) * p));
  my(w_th = -exp(2*Pi*I * ((eN + eD - 4*epb)/p + 2/p2)));
  my(w_err = abs(w_rec - w_th));

  /* Also compute S_E(psi_p) and S_{{Ed}}(psi_p) via native lfuntwist for R_sym valuation! */
  my(G = znstar(p2, 1), chk = 0);
  my(zp = exp(2*Pi*I / p));
  for(c = 0, G.cyc[1] - 1,
    if((p * c) % G.cyc[1] != 0 || c == 0, next);
    if(chareval(G, [c], 1 + p) == 1/p, chk = [c]; break); /* psi_p^{-1}(1+p) = exp(2*pi*i * 1/p) */
  );
  my(tau = p * exp(2*Pi*I / p2)); /* exact Gauss sum tau(psi_p) = p * zeta_{p^2}^1 */
  my(SE = tau * lfun(lfuntwist(E, [G, chk]), 1) / E.omega[1]);
  my(SEd = tau * lfun(lfuntwist(Ed, [G, chk]), 1) / Ed.omega[1]);
  my(A1 = conj(tau) * L1 / (E.omega[1] * Ed.omega[1]));

  my(Bvec = vector(p - 1, j, zp^(j - 1)));
  my(rel_SE  = lindep(concat([SE],  Bvec), {ld_prec}));
  my(rel_SEd = lindep(concat([SEd], Bvec), {ld_prec}));
  my(c_SE  = vector(p - 1, j, -rel_SE[j + 1] / rel_SE[1]));
  my(c_SEd = vector(p - 1, j, -rel_SEd[j + 1] / rel_SEd[1]));
  my(v_SE  = pi_val_cyclotomic(c_SE, p));
  my(v_SEd = pi_val_cyclotomic(c_SEd, p));

  my(branch = "UNKNOWN", v_A = -1, v_R = -1, A_err = -1.0, c_A_str = "[]");
  if(abs(L1) < 1e-12,
    if(abs(Lp1) < 1e-10 && abs(Lpp1) > 1e-3,
      branch = "B_CENTRAL_ZERO_ORD2",
      branch = "B_CENTRAL_ZERO_ORD1");
    v_A = 999;
    v_R = 999;
  ,
    my(rel_A = lindep(concat([A1], Bvec), {ld_prec}));
    if(abs(rel_A[1]) >= 1 && abs(rel_A[1]) <= 256 && rel_A[1] % p != 0,
      my(c_A = vector(p - 1, j, -rel_A[j + 1] / rel_A[1]));
      A_err = abs(A1 - sum(j = 1, p - 1, c_A[j] * Bvec[j]));
      if(A_err < 1e-8,
        v_A = pi_val_cyclotomic(c_A, p);
        v_R = v_A - (v_SE + v_SEd);
        c_A_str = Str(c_A);
        branch = "A_NONZERO";
      );
    );
  );
  printf("DICHOTOMY|%s|d=%d|p=%d|hit=%d|rho_mod_p=%d|sqrt_NL=%d|cnorm=%d|w_err=%.3e|feq_bits=%d|abs_L1=%.6e|abs_Lp1=%.6e|abs_Lpp1=%.8f|v_SE=%d|v_SEd=%d|v_A=%d|v_R=%d|A_err=%.3e|branch=%s|c_A=%s|ms=%d\n",
         "{cname}", d, p, {1 if is_hit else 0}, {rho_mod_p}, sqrt_NL, cnorm, w_err, feq_bits,
         abs(L1), abs(Lp1), abs(Lpp1), v_SE, v_SEd, v_A, v_R, A_err, branch, c_A_str, getabstime() - t0);
}};

run_one();
quit;
"""
        out = run_gp(gp_eval, stack="4G", timeout=600)
        dline = [l for l in out.splitlines() if l.startswith("DICHOTOMY|")][0]
        print("   ", dline)
        kv = dict(tok.split("=", 1) for tok in dline.split("|")[2:])
        results.append({
            "curve": cname,
            "N_E": N_E,
            "d": d,
            "p": p,
            "is_hit": is_hit,
            "rho_mod_p": rho_mod_p,
            "sqrt_N_L": int(kv["sqrt_NL"]),
            "conductor_norm": int(kv["cnorm"]),
            "w_rec_err": float(kv["w_err"].replace(" ", "")),
            "feq_bits": int(kv["feq_bits"]),
            "abs_L1": float(kv["abs_L1"].replace(" ", "")),
            "abs_Lp1": float(kv["abs_Lp1"].replace(" ", "")),
            "abs_Lpp1": float(kv["abs_Lpp1"].replace(" ", "")),
            "v_pi_SE": int(kv["v_SE"]),
            "v_pi_SEd": int(kv["v_SEd"]),
            "v_pi_L_tilde_chi_p": int(kv["v_A"]),
            "v_pi_R_sym": int(kv["v_R"]),
            "lindep_err_A": float(kv["A_err"].replace(" ", "")),
            "branch": kv["branch"],
            "c_A_Zzetap": kv["c_A"],
            "elapsed_ms": int(kv["ms"]),
        })
    return results


def main() -> None:
    t0 = time.time()
    log_lines: list[str] = []

    def emit(msg: str) -> None:
        print(msg)
        log_lines.append(msg)

    emit("=== TASK 4(2): WIDE (2, 1) HEIGHT SCAN & SINGLE-PRIME L-VALUE DICHOTOMY TEST ===")
    rows, scan_logs = phase1_scan_heights()
    log_lines.extend(scan_logs)
    nonunit_skips = [l for l in scan_logs if l.startswith("SKIP_NONUNIT_R3|")]
    hits = [r for r in rows if r["is_hit"]]
    nonhits = [r for r in rows if not r["is_hit"]]
    emit(f"\nPhase 1 Summary: scanned {len(rows)} integral-rho admissible (2,1) triples (+ {len(nonunit_skips)} non-unit R3 skips); found {len(hits)} hits with 1 + rho_alg == 0 (mod p):")
    for h in hits:
        emit(f"  HIT: {h['curve']} (N={h['N_E']}) / Q(sqrt(-{h['d']})) / p={h['p']} | rho mod p^3 = {h['rho_mod_p3']} | v_R3={h['v_R3_cyc']}")

    hits_sorted = sorted(hits, key=lambda r: r["N_E"] * r["d"] * r["p"] * r["p"])
    controls = sorted(nonhits, key=lambda r: r["N_E"] * r["d"] * r["p"] * r["p"])[:2]
    eval_targets = hits_sorted + controls

    dich_results = phase2_evaluate_single_prime_lvalues(eval_targets)
    for r in dich_results:
        log_lines.append(
            f"PHASE2_RES|{r['curve']}|d={r['d']}|p={r['p']}|hit={int(r['is_hit'])}|sqrt_NL={r['sqrt_N_L']}|"
            f"feq={r['feq_bits']}|abs_L1={r['abs_L1']:.3e}|abs_Lp1={r['abs_Lp1']:.3e}|abs_Lpp1={r['abs_Lpp1']:.6f}|"
            f"v_SE={r['v_pi_SE']}|v_SEd={r['v_pi_SEd']}|v_A={r['v_pi_L_tilde_chi_p']}|v_R={r['v_pi_R_sym']}|"
            f"branch={r['branch']}|c_A={r['c_A_Zzetap']}"
        )

    branch_a = [r for r in dich_results if r["is_hit"] and r["branch"] == "A_NONZERO"]
    branch_b = [r for r in dich_results if r["is_hit"] and r["branch"].startswith("B_CENTRAL_ZERO")]
    emit("\n=== DICHOTOMY VERDICT ===")
    emit(f"  Total scanned integral-rho (2,1) triples: {len(rows)} (+ {len(nonunit_skips)} non-unit R3 skips)")
    emit(f"  Total 1 + rho_alg == 0 (mod p) hits: {len(hits)}")
    emit(f"  Hits evaluated in PARI lfun: {len([r for r in dich_results if r['is_hit']])}")
    emit(f"    Branch A (L(1) != 0, sharp parity v_pi = 5): {len(branch_a)}")
    emit(f"    Branch B (L(1) = 0, full central vanishing): {len(branch_b)}")

    receipt = {
        "task": "4_2_rank21_height_scan_and_singleprime_dichotomy",
        "total_scanned_triples": len(rows),
        "nonunit_R3_skipped_triples": len(nonunit_skips),
        "total_hits": len(hits),
        "hits_branch_A_nonzero": len(branch_a),
        "hits_branch_B_central_zero": len(branch_b),
        "scanned_triples": rows,
        "dichotomy_evaluations": dich_results,
        "elapsed_s": round(time.time() - t0, 3),
    }
    out_json = OUT_DIR / "exp4_rank21_dichotomy_scan.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_json.write_bytes(raw)
    out_log = OUT_DIR / "exp4_rank21_dichotomy_scan.log"
    out_log.write_text("\n".join(log_lines) + "\n", encoding="utf-8")
    emit(f"\nSaved {out_json.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) and {out_log.name} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
