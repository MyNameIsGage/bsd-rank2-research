"""
Grand Prix Wave 4 - Pre-Registered Blind Predictions for Codex Round 2:
Computes ONLY the exact algebraic 3x3 height matrices H_c, H_a and canonical cross-height ratio
rho_alg = -Q_cross / R_3^{cyc} (with full O(p^7) self-tests) for two UNTESTED pairs on 571b1:
  1. 571b1 ([0,1,1,-4,2], P=[1,0], Q=[0,1]) over F = Q(sqrt(-3)) at p = 7 (tiny sqNL = 83,937):
     rho_alg == 2 (mod 7) => predicts v_pi = 3 and L_7(chi_p^{-1})/L_7(chi_cyc) == 4 (mod 7)!
  2. 571b1 over F = Q(sqrt(-19)) at p = 5 (sqNL = 271,225):
     rho_alg == 4 == -1 (mod 5) => predicts extra pi-adic zero v_pi(A_{chi_p}) >= 4!
STRICTLY NO degree-4 L-function is evaluated here — 100% blind pre-registration for Round 2!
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
  my(reg_x = xw - 1/'x^2);
  my(int1 = intformal(reg_x)); int1 -= polcoef(int1, 0);
  return([wt, -intformal(int1)]);
};
eval_sigma_p(t, wt, lsig0, c_shift) = {
  my(w = subst(truncate(wt), 'x, t));
  return(w * exp(subst(truncate(lsig0), 'x, w) - (c_shift / 2) * w^2));
};
h_pari_can(E, p, prec_p, X) = {
  my(v = ellpadicheight(E, p, prec_p, X));
  if(type(v) == "t_VEC", return(v[1] - ellpadics2(E, p, prec_p) * v[2]), return(v));
};
calibrate_sigma(E, P, Q, p, prec_p) = {
  my(ser = build_sigma_series(E, p, prec_p, prec_p + 6), wt = ser[1], lsig0 = ser[2]);
  my(m = p + 1 - ellap(E, p), S = elladd(E, P, Q));
  my(mP = ellmul(E, P, m), mQ = ellmul(E, Q, m), mS = ellmul(E, S, m));
  my(hP = h_pari_can(E, p, prec_p, P), hQ = h_pari_can(E, p, prec_p, Q), hS = h_pari_can(E, p, prec_p, S));
  my(dP = sqrtint(denominator(mP[1])), tP = -mP[1]/mP[2] + O(p^(prec_p + 2)));
  my(wP = subst(truncate(wt), 'x, tP));
  my(sig0P = wP * exp(subst(truncate(lsig0), 'x, wP)));
  my(c_shift = (hP - (-2 * log(sig0P / dP) / m^2)) / (wP / m)^2);
  my(chkQ = -2 * log(eval_sigma_p(-mQ[1]/mQ[2] + O(p^(prec_p + 2)), wt, lsig0, c_shift) / sqrtint(denominator(mQ[1]))) / m^2);
  my(chkS = -2 * log(eval_sigma_p(-mS[1]/mS[2] + O(p^(prec_p + 2)), wt, lsig0, c_shift) / sqrtint(denominator(mS[1]))) / m^2);
  printf("CAL|p=%d|diffQ=%d|diffS=%d\n", p, valuation(chkQ - hQ, p), valuation(chkS - hS, p));
  return([wt, lsig0, c_shift]);
};
eval_F_heights(E, bnf, X, m, p, prec_p, sqd_p, wt, lsig0, c_shift) = {
  my(mX = ellmul(E, X, m), xm = mX[1], ym = mX[2]);
  my(I_den = idealnumden(bnf.nf, xm)[2]);
  my(pr = bnfisprincipal(bnf, I_den, 3));
  my(B_alg = nfbasistoalg(bnf.nf, pr[2]), t_alg = -xm / ym);
  my(t1 = subst(lift(t_alg), variable(bnf.pol), sqd_p) + O(p^(prec_p + 2)));
  my(t2 = subst(lift(t_alg), variable(bnf.pol), -sqd_p) + O(p^(prec_p + 2)));
  my(B1 = subst(lift(B_alg), variable(bnf.pol), sqd_p) + O(p^(prec_p + 2)));
  my(B2 = subst(lift(B_alg), variable(bnf.pol), -sqd_p) + O(p^(prec_p + 2)));
  my(w1 = eval_sigma_p(t1, wt, lsig0, c_shift)^2 / B1, w2 = eval_sigma_p(t2, wt, lsig0, c_shift)^2 / B2);
  return([-log(w1 * w2) / m^2, -log(w1 / w2) / m^2]);
};
prereg(lbl, ainvs, P, Q, d, p, prec_p) = {
  my(E = ellinit(ainvs), Ed = elltwist(E, -d), P3_tw = ellheegner(Ed));
  my(bnf = bnfinit('a^2 + d));
  my(r4 = E.c4 / Ed.c4, r6 = E.c6 / Ed.c6, qrat = abs((r6/r4)/d));
  my(k_rat = sqrtint(numerator(qrat)) / sqrtint(denominator(qrat)));
  my(u_alg = Mod(k_rat * 'a, 'a^2 + d));
  my(s_tr = (u_alg * Ed.a1 - E.a1) / 2);
  my(r_tr = (u_alg^2 * Ed.a2 - E.a2 + s_tr * E.a1 + s_tr^2) / 3);
  my(t_tr = (u_alg^3 * Ed.a3 - E.a3 - r_tr * E.a1) / 2);
  my(P3 = [u_alg^2 * P3_tw[1] + r_tr, u_alg^3 * P3_tw[2] + s_tr * u_alg^2 * P3_tw[1] + t_tr]);
  my(cal = calibrate_sigma(E, P, Q, p, prec_p), sqd_p = sqrt(-d + O(p^(prec_p + 2))), m = p + 1 - ellap(E, p));
  my(PF = [Mod(P[1], 'a^2 + d), Mod(P[2], 'a^2 + d)], QF = [Mod(Q[1], 'a^2 + d), Mod(Q[2], 'a^2 + d)]);
  my(rP = eval_F_heights(E, bnf, PF, m, p, prec_p, sqd_p, cal[1], cal[2], cal[3]));
  my(rQ = eval_F_heights(E, bnf, QF, m, p, prec_p, sqd_p, cal[1], cal[2], cal[3]));
  my(rP3 = eval_F_heights(E, bnf, P3, m, p, prec_p, sqd_p, cal[1], cal[2], cal[3]));
  my(rPQ = eval_F_heights(E, bnf, elladd(E, PF, QF), m, p, prec_p, sqd_p, cal[1], cal[2], cal[3]));
  my(rP13 = eval_F_heights(E, bnf, elladd(E, PF, P3), m, p, prec_p, sqd_p, cal[1], cal[2], cal[3]));
  my(rQ13 = eval_F_heights(E, bnf, elladd(E, QF, P3), m, p, prec_p, sqd_p, cal[1], cal[2], cal[3]));
  my(r2P13 = eval_F_heights(E, bnf, ellmul(E, elladd(E, PF, P3), 2), m, p, prec_p, sqd_p, cal[1], cal[2], cal[3]));
  my(tr_min, Edm = ellminimalmodel(Ed, &tr_min), P3_min = ellchangepoint(P3_tw, tr_min));
  my(hP3_pari = 2 * h_pari_can(Edm, p, prec_p, P3_min));
  my(h11 = rP[1], h22 = rQ[1], h33 = rP3[1], h12 = (rPQ[1] - h11 - h22)/2);
  my(h13 = (rP13[1] - h11 - h33)/2, h23 = (rQ13[1] - h22 - h33)/2);
  my(a1 = rP13[2]/2, a2 = rQ13[2]/2);
  my(R3 = h33 * (h11*h22 - h12^2), Qc = h22*a1^2 - 2*h12*a1*a2 + h11*a2^2, rho = -Qc/R3);
  my(rm = lift(truncate(rho + O(p))) % p, pred = lift(Mod(-1, p)/8 * (1 + rm)));
  printf("PREREG|%s|d=%d|p=%d|v_hcP3=%d|v_ha2=%d|v_ortho13=%d|v_ortho23=%d|rho_mod_p=%d|pred_ratio_mod_p=%d|rho=%s\n",
         lbl, d, p, valuation(rP3[1] - hP3_pari, p), valuation(r2P13[2] - 4*rP13[2], p),
         valuation(h13, p), valuation(h23, p), rm, pred, Str(rho + O(p^4)));
};
prereg("571b1", [0,1,1,-4,2], [1,0], [0,1], 3, 7, 7);
prereg("571b1", [0,1,1,-4,2], [1,0], [0,1], 19, 5, 7);
"""
    lines = run_gp(gp_code, timeout=60)
    for l in lines:
        print(" ", l)
    out = {"gp_lines": lines, "elapsed_s": round(time.time() - t0, 3)}
    out_path = OUT_DIR / "codex_round2_preregistered_predictions.json"
    raw = (json.dumps(out, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"Saved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
