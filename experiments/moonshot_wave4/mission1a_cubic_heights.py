"""
Grand Prix Wave 4 - Mission 1A (Algebraic Cubic Forms + Conductor Sizing):
Computes exact 3x3 cyclotomic & anticyclotomic p-adic height matrices H_c, H_a and
canonical cross-height ratios rho_alg = -Q_cross / R_3^{cyc} to O(p^5) for:
  1. 389a1 over F = Q(sqrt(-19)), p = 5  (re-confirm Wave 3 pre-registered rho_alg == -1 mod 5)
  2. 389a1 over F = Q(sqrt(-11)), p = 5  (new Heegner field, h_F = 1, sqNL = 106,975)
  3. 433a1 over F = Q(sqrt(-3)),  p = 7  (NEW CURVE + NEW FIELD + NEW PRIME p = 7, h_F = 1, sqNL = 63,651)
  4. 389a1 over F = Q(sqrt(-19)), p = 7  (also check p = 7 on D = -19!)
Also queries PARI lfuninit for the exact number of Dirichlet terms B required at prec=12,15!
"""
import hashlib
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moonshot_nonsplit_blitz"))
from ss_blitz_389a1 import run_gp

OUT_DIR = Path(__file__).resolve().parent


def main():
    t0 = time.time()
    gp_code = r"""
build_sigma_series(E, p, prec_p, deg_w) = {
  my(pt = ellformalpoint(E, deg_w + 4), xt = pt[1]);
  my(wt = ellformallog(E, deg_w + 4));
  my(tw = serreverse(wt));
  my(xw = subst(xt, 'x, tw));
  my(s2 = ellpadics2(E, p, prec_p));
  my(reg_x = xw - 1/'x^2);
  my(int1 = intformal(reg_x));
  int1 -= polcoef(int1, 0);
  my(int2 = intformal(int1));
  my(lsig0 = -int2);
  return([wt, lsig0, s2]);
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

calibrate_sigma(E, P, Q, p, prec_p) = {
  my(ser = build_sigma_series(E, p, prec_p, prec_p + 6), wt = ser[1], lsig0 = ser[2], s2 = ser[3]);
  my(m = p + 1 - ellap(E, p));
  my(S = elladd(E, P, Q));
  my(mP = ellmul(E, P, m), mQ = ellmul(E, Q, m), mS = ellmul(E, S, m));
  my(hP = h_pari_can(E, p, prec_p, P), hQ = h_pari_can(E, p, prec_p, Q), hS = h_pari_can(E, p, prec_p, S));
  my(hPQ = (hS - hP - hQ) / 2, reg_chk = ellpadicregulator(E, p, prec_p, [P, Q]));
  my(dP = sqrtint(denominator(mP[1])), tP = -mP[1]/mP[2] + O(p^(prec_p + 2)));
  my(wP = subst(truncate(wt), 'x, tP));
  my(sig0P = wP * exp(subst(truncate(lsig0), 'x, wP)));
  my(h0P_2 = -2 * log(sig0P / dP) / m^2);
  my(c_shift = (hP - h0P_2) / (wP / m)^2);
  my(dQ = sqrtint(denominator(mQ[1])), tQ = -mQ[1]/mQ[2] + O(p^(prec_p + 2)));
  my(sigQ = eval_sigma_p(tQ, wt, lsig0, c_shift));
  my(chkQ = -2 * log(sigQ / dQ) / m^2);
  my(dS = sqrtint(denominator(mS[1])), tS = -mS[1]/mS[2] + O(p^(prec_p + 2)));
  my(sigS = eval_sigma_p(tS, wt, lsig0, c_shift));
  my(chkS = -2 * log(sigS / dS) / m^2);
  printf("SIGMA_CAL|p=%d|v_reg_chk=%d|diffQ_v=%d|diffS_v=%d\n",
         p, valuation(hP*hQ - hPQ^2 - reg_chk, p), valuation(chkQ - hQ, p), valuation(chkS - hS, p));
  return([wt, lsig0, c_shift]);
};

eval_F_heights(E, bnf, X, m, p, prec_p, sqd_p, wt, lsig0, c_shift) = {
  my(mX = ellmul(E, X, m));
  my(xm = mX[1], ym = mX[2]);
  my(I_den = idealnumden(bnf.nf, xm)[2]);
  my(pr = bnfisprincipal(bnf, I_den, 3));
  if(pr[1] != 0, error("ideal not principal!"));
  my(B_alg = nfbasistoalg(bnf.nf, pr[2]));
  my(t_alg = -xm / ym);
  my(t1 = subst(lift(t_alg), variable(bnf.pol), sqd_p) + O(p^(prec_p + 2)));
  my(t2 = subst(lift(t_alg), variable(bnf.pol), -sqd_p) + O(p^(prec_p + 2)));
  my(B1 = subst(lift(B_alg), variable(bnf.pol), sqd_p) + O(p^(prec_p + 2)));
  my(B2 = subst(lift(B_alg), variable(bnf.pol), -sqd_p) + O(p^(prec_p + 2)));
  my(sig1 = eval_sigma_p(t1, wt, lsig0, c_shift));
  my(sig2 = eval_sigma_p(t2, wt, lsig0, c_shift));
  my(w1 = sig1^2 / B1, w2 = sig2^2 / B2);
  my(hc = -log(w1 * w2) / m^2);
  my(ha = -log(w1 / w2) / m^2);
  return([hc, ha]);
};

analyze_case(lbl, ainvs, P, Q, d, p, prec_p) = {
  my(E = ellinit(ainvs));
  my(Ed = elltwist(E, -d));
  my(P3_tw = ellheegner(Ed));
  if(!ellisoncurve(Ed, P3_tw), error("ellheegner failed"));
  my(bnf = bnfinit('a^2 + d));
  my(r4 = E.c4 / Ed.c4, r6 = E.c6 / Ed.c6);
  my(u2_rat = r6 / r4);
  my(qrat = abs(u2_rat / d));
  my(k_rat = sqrtint(numerator(qrat)) / sqrtint(denominator(qrat)));
  my(u_alg = Mod(k_rat * 'a, 'a^2 + d));
  my(s_tr = (u_alg * Ed.a1 - E.a1) / 2);
  my(r_tr = (u_alg^2 * Ed.a2 - E.a2 + s_tr * E.a1 + s_tr^2) / 3);
  my(t_tr = (u_alg^3 * Ed.a3 - E.a3 - r_tr * E.a1) / 2);
  my(P3 = [u_alg^2 * P3_tw[1] + r_tr, u_alg^3 * P3_tw[2] + s_tr * u_alg^2 * P3_tw[1] + t_tr]);
  if(!ellisoncurve(E, P3), error("P3 not on E(F)!"));

  my(cal = calibrate_sigma(E, P, Q, p, prec_p), wt = cal[1], lsig0 = cal[2], c_shift = cal[3]);
  my(sqd_p = sqrt(-d + O(p^(prec_p + 2))));
  /* Note: if Tamagawa numbers of E over F have factors, multiply m by lcm of local component group orders!
     For 389a1 (N=389, split mult c=1 -> over F still c=1) and 433a1 (N=433, split mult c=1 -> over F still c=1)! */
  my(m = p + 1 - ellap(E, p));
  my(PF = [Mod(P[1], 'a^2 + d), Mod(P[2], 'a^2 + d)]);
  my(QF = [Mod(Q[1], 'a^2 + d), Mod(Q[2], 'a^2 + d)]);
  my(rP   = eval_F_heights(E, bnf, PF, m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rQ   = eval_F_heights(E, bnf, QF, m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rP3  = eval_F_heights(E, bnf, P3, m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rPQ  = eval_F_heights(E, bnf, elladd(E, PF, QF), m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rP13 = eval_F_heights(E, bnf, elladd(E, PF, P3), m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rQ13 = eval_F_heights(E, bnf, elladd(E, QF, P3), m, p, prec_p, sqd_p, wt, lsig0, c_shift));

  my(tr_min, Edmin = ellminimalmodel(Ed, &tr_min), P3_min = ellchangepoint(P3_tw, tr_min));
  my(hP3_pari = 2 * h_pari_can(Edmin, p, prec_p, P3_min));
  my(r2P13 = eval_F_heights(E, bnf, ellmul(E, elladd(E, PF, P3), 2), m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(r3P13 = eval_F_heights(E, bnf, ellmul(E, elladd(E, PF, P3), 3), m, p, prec_p, sqd_p, wt, lsig0, c_shift));

  my(h11 = rP[1], h22 = rQ[1], h33 = rP3[1], h12 = (rPQ[1] - h11 - h22) / 2);
  my(h13_c = (rP13[1] - h11 - h33) / 2, h23_c = (rQ13[1] - h22 - h33) / 2);
  my(a1 = rP13[2] / 2, a2 = rQ13[2] / 2);

  my(detM = h11 * h22 - h12^2);
  my(R3_cyc = h33 * detM);
  my(Q_cross = h22 * a1^2 - 2 * h12 * a1 * a2 + h11 * a2^2);
  my(ratio = -Q_cross / R3_cyc);
  my(lg = log(1 + p + O(p^(prec_p + 2))));
  my(rho_modp = if(valuation(ratio, p) >= 0, lift(truncate(ratio + O(p))) % p, -999));

  printf("SELFTEST|%s|d=%d|p=%d|v_hcP3=%d|v_ha2=%d|v_ha3=%d|v_ortho13=%d|v_ortho23=%d|v_haP=%d|v_haP3=%d\n",
         lbl, d, p, valuation(rP3[1] - hP3_pari, p),
         valuation(r2P13[2] - 4 * rP13[2], p), valuation(r3P13[2] - 9 * rP13[2], p),
         valuation(h13_c, p), valuation(h23_c, p), valuation(rP[2], p), valuation(rP3[2], p));
  printf("CUBIC|%s|d=%d|p=%d|P3_tw=%s|v_R3=%d|v_Qc=%d|v_rho=%d|rho_mod_p=%d|one_plus_rho_mod_p=%d|rho=%s\n",
         lbl, d, p, Str(P3_tw), valuation(R3_cyc/lg^3, p), valuation(Q_cross/lg^3, p), valuation(ratio, p),
         rho_modp, if(rho_modp >= 0, (1 + rho_modp) % p, -999), Str(ratio + O(p^4)));
};

analyze_case("389a1", [0,1,1,-2,0], [0,0], [1,0], 19, 5, 7);
analyze_case("389a1", [0,1,1,-2,0], [0,0], [1,0], 11, 5, 7);
analyze_case("433a1", [1,0,0,0,1], [0,1], [-1,1], 3, 7, 7);
analyze_case("389a1", [0,1,1,-2,0], [0,0], [1,0], 19, 7, 7);

/* Check lfun required B sizes for degree-4 conductors! */
check_B(tag, N_L) = {
  for(bprec = 40, 64,
    if(bprec != 40 && bprec != 48 && bprec != 56 && bprec != 64, next);
    default(realbitprecision, bprec);
    my(Ld = lfuncreate([(n)->vector(n), (n)->vector(n), [0, 0, 1, 1], 2, N_L, 0]));
    my(B = lfuncost(Ld, [1])[1]);
    printf("LFUNCOST|%s|N_L=%d|bits=%d|B=%d\n", tag, N_L, bprec, B);
  );
};
check_B("389_d4_p5",  389^2 * 100^2);
check_B("433_d3_p7",  433^2 * 147^2);
check_B("389_d11_p5", 389^2 * 275^2);
check_B("389_d19_p5", 389^2 * 475^2);
"""
    lines = run_gp(gp_code, timeout=85)
    for line in lines:
        print(" ", line)
    receipt = {"gp_lines": lines, "elapsed_s": round(time.time() - t0, 3)}
    out_json = OUT_DIR / "mission1a_cubic_heights.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_json.write_bytes(raw)
    print(f"\nSaved {out_json.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
