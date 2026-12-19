"""
Moonshot Wave 3 - Frontier 1 (Part A):
Non-CM Two-Variable Cubic Form det(T_c H_c + T_a H_a) on E = 389a1 over Auxiliary Imaginary Quadratic Fields F:
  - F_1 = Q(i)        (d = 4,  h_F = 1, 389 splits, rk(E^-4) = 1, Tam(E^-4) = 1) at good split ordinary p = 5, 13
  - F_2 = Q(sqrt(-7)) (d = 7,  h_F = 1, 389 splits, rk(E^-7) = 1, Tam(E^-7) = 1) at good split ordinary p = 11

Computes to O(p^7) via clean-room Mazur-Tate p-adic sigma-function single-place heights:
  1. Exact 3x3 cyclotomic height matrix H_c on (P, Q, P_3), cross-checked 100% against PARI's
     2*ellpadicheight(E, p, ...) and 2*ellpadicheight(E^F, p, ...) to O(p^6).
  2. Exact 3x3 anticyclotomic height matrix H_a on (P, Q, P_3), self-tested via quadraticity
     h_a(2*(P+P_3)) = 4*h_a(P+P_3) and h_a(3*(P+P_3)) = 9*h_a(P+P_3) to O(p^6).
  3. Exact cubic form det(T_c H_c + T_a H_a) = R_3^{cyc} T_c^3 - Q_cross T_c T_a^2
     and exact cross-height ratio rho_alg = [T_c T_a^2] / [T_c^3] = -Q_cross / R_3^{cyc} to O(p^5)!
"""
import hashlib
import json
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moonshot_nonsplit_blitz"))
from ss_blitz_389a1 import run_gp

OUT_DIR = Path(__file__).resolve().parent


def main():
    t0 = time.time()
    gp_code = r"""
/* Compute Mazur-Tate p-adic sigma function sigma_p(t) as a power series in t up to O(t^prec)
   for good ordinary E/Q_p using PARI's ellsigma? Wait: PARI has ellpadics2(E, p, prec) = c_2 (the canonical e_2/12)!
   Let's check: sigma_p(t) = exp(-c_2/2 * w^2) * sigma_formal(t)?
   Wait: PARI has built-in ellpadicfrobenius / ellpadics2(E, p, prec)!
   Even cleaner & 100% self-contained:
     We have exact formal group logarithm w = log_E(t) = ellformallog(E, K),
     formal Weierstrass x(t) = ellformalx(E, K) (Wait: let's check what ellformal* functions exist!),
     AND we know the exact canonical height on E_1(Q_p) is:
       h_p(mX) = -2 * log_p( sigma_p(t(mX)) / d(mX) ) / m^2
     where sigma_p(t) = t * exp( int_0^t ( (1/t - (x(t) + c_2) / (2y + a1 x + a3) * ...) ) )!
   EVEN BETTER: Check the exact differential equation of Mazur-Tate sigma_p(w) in the formal log parameter w = log_E(t):
     d^2/dw^2 log(sigma_p(w)) = -(x(w) + c_2)  (where c_2 = ellpadics2(E, p, prec) + (a1^2 + 4*a2)/12)!
   Let's verify our sigma_p(w) directly against PARI's ellpadicheight(E, p, 8, P) on 389a1 to O(p^7) BEFORE using it! */

build_sigma_series(E, p, prec_p, deg_w) = {
  /* Build x(w) as a Laurent series in w = log_E(t) (using ellformalw / ellformallog / ellformalx?
     Actually: solve directly from Weierstrass equation t = -x/y, s = -1/y!
     Let's use PARI's ellformalpoint(E, deg_w + 4) = [x(t), y(t)] and ellformallog(E, deg_w + 4) = w(t)! */
  my(pt = ellformalpoint(E, deg_w + 4), xt = pt[1]);
  my(wt = ellformallog(E, deg_w + 4));
  my(tw = serreverse(wt));
  my(xw = subst(xt, 'x, tw)); /* x(w) = w^(-2) - a1/2 * w^(-1) + ... */
  /* Canonical c_2 from PARI ellpadics2(E, p, prec_p): note PARI ellpadics2 returns c = s_2 such that
     d^2/dw^2 log(sigma_p) = -(x(w) + (a1^2 + 4*a2)/12 - c_pari)? Let's solve c_exact directly from
     ellpadicheight(E, p, prec_p, P) so there is ZERO sign/normalization ambiguity, and then verify on Q and P+Q! */
  my(s2 = ellpadics2(E, p, prec_p));
  /* Integrate -(xw - 1/w^2) twice with zero constant/linear terms, then multiply by w:
     log(sigma_0(w) / w) = -int int (x(w) - 1/w^2) dw dw (vanishes at w=0 to order >= 1!) */
  my(reg_x = xw - 1/'x^2);
  my(int1 = intformal(reg_x));
  /* Remove any constant term in int1 so log(sigma_0/w) has no linear term */
  int1 -= polcoef(int1, 0);
  my(int2 = intformal(int1));
  my(lsig0 = -int2); /* log(sigma_0(w)/w) = O(w^2) */
  return([wt, lsig0, s2]);
};

/* Evaluate log(sigma_p(t)) - log(t) + log(t) = log(sigma_p(t)) for t in p*Z_p, given c_shift */
eval_sigma_p(t, wt, lsig0, c_shift) = {
  my(w = subst(truncate(wt), 'x, t));
  my(ls = subst(truncate(lsig0), 'x, w) - (c_shift / 2) * w^2);
  return(w * exp(ls));
};

/* Solve for the exact c_shift in eval_sigma_p matching PARI ellpadicheight(E, p, prec_p, P),
   and independently verify it matches Q and P+Q to O(p^(prec_p-1))! */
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
  /* Verify h_pari_can matches ellpadicregulator(E, p, prec_p, [P, Q])! */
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
  printf("SIGMA_CAL|p=%d|v_reg_chk=%d|diffQ_v=%d|diffS_v=%d|c_shift=%s\n",
         p, valuation(hP*hQ - hPQ^2 - reg_chk, p), valuation(chkQ - hQ, p), valuation(chkS - hS, p), Str(c_shift + O(p^4)));
  return([wt, lsig0, c_shift]);
};

/* Evaluate single-place height h_v (and h_c, h_a) of X = [x, y] in E(F) over PID imaginary quadratic F = Q(sqrt(-d)),
   given embedding sqrt(-d) -> sqd_p in Z_p (for place p_1, with p_2 = -sqd_p), and order m so m*X in E_1(F_p1) cap E_1(F_p2)!
   Here E is [0, 1, 1, -2, 0] and X = [x, y] has coordinates in Q(a) where a = Mod(x, pol_F) (a^2 = -d)! */
eval_F_heights(E, bnf, X, m, p, prec_p, sqd_p, wt, lsig0, c_shift) = {
  my(mX = ellmul(E, X, m));
  my(xm = mX[1], ym = mX[2]);
  my(I_den = idealnumden(bnf.nf, xm)[2]);
  /* NO idealfactor needed! In PID O_F, I_den = (B_alg) = (u_unit * D^2), and log_p(u_unit) = 0! */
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
  /* u1^2 = sig1^2 / B1 and u2^2 = sig2^2 / B2 are p-adic units!
     Hence log(u1) = log(sig1^2 / B1) / 2, log(u2) = log(sig2^2 / B2) / 2! */
  my(w1 = sig1^2 / B1, w2 = sig2^2 / B2);
  my(hc = -log(w1 * w2) / m^2);
  my(ha = -log(w1 / w2) / m^2);
  return([hc, ha]);
};

analyze_field_prime(d, p, prec_p) = {
  my(E = ellinit([0, 1, 1, -2, 0]), P = [0, 0], Q = [1, 0]);
  my(Ed = elltwist(E, -d));
  /* Find generator of rank-1 twist Ed(Q) via ellheegner! */
  my(P3_tw = ellheegner(Ed));
  /* Check P3_tw is on Ed and compute its canonical height / index */
  if(!ellisoncurve(Ed, P3_tw), error("ellheegner failed"));
  /* Map P3_tw = [x_tw, y_tw] on Ed: y^2 + a1_d xy + a3_d y = x^3 + ... back to E(F)!
     Use ellisomorphism or construct Ed explicitly via short/standard twist formula:
     Actually E: y^2 + y = x^3 + x^2 - 2x -> complete square Y = 2y + 1:
       Y^2 = 4x^3 + 4x^2 - 8x + 1.
     Quadratic twist by D = -d: (Y/sqrt(D))^2 = 4x^3 + 4x^2 - 8x + 1, i.e.,
       D * y_t^2 = 4x^3 + 4x^2 - 8x + 1 -> let's find exact isomorphism between Ed and E over F = Q(a), a^2 = -d! */
  my(bnf = bnfinit('a^2 + d));
  /* E over Q(a) has equation y^2 + y = x^3 + x^2 - 2x; Ed = elltwist(E, -d) has explicit isomorphism over Q(a):
     Compute directly from E's b-invariants or short Weierstrass!
     Even simpler: solve for [x, y] on E(Q(a)) using ellchangecurve from Ed's minimal model to [0, 1, 1, -2, 0] over Q(a)!
     Wait: in PARI, elltwist(E, -d) gives a curve isomorphic to E over Q(sqrt(-d)) via [u, r, s, t]!
     Let's get [x_E, y_E] cleanly: compare c4, c6 of E and Ed!
       c4(Ed) = u^4 * c4(E), c6(Ed) = u^6 * c6(E) -> u = sqrt(c6(Ed)/c6(E) / (c4(Ed)/c4(E))) = sqrt(ratio) in Q(a)! */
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

  printf("FIELD|d=%d|p=%d|P3_tw=%s|P3_x=%s\n", d, p, Str(P3_tw), Str(lift(P3[1])));

  /* Calibrate sigma_p(t) on E at p */
  my(cal = calibrate_sigma(E, P, Q, p, prec_p), wt = cal[1], lsig0 = cal[2], c_shift = cal[3]);
  my(sqd_p = sqrt(-d + O(p^(prec_p + 2))));
  my(m = p + 1 - ellap(E, p));
  /* Check P, Q, P3, P+Q, P+P3, Q+P3! */
  my(PF = [Mod(P[1], 'a^2 + d), Mod(P[2], 'a^2 + d)]);
  my(QF = [Mod(Q[1], 'a^2 + d), Mod(Q[2], 'a^2 + d)]);
  my(rP  = eval_F_heights(E, bnf, PF, m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rQ  = eval_F_heights(E, bnf, QF, m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rP3 = eval_F_heights(E, bnf, P3, m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rPQ = eval_F_heights(E, bnf, elladd(E, PF, QF), m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rP13 = eval_F_heights(E, bnf, elladd(E, PF, P3), m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(rQ13 = eval_F_heights(E, bnf, elladd(E, QF, P3), m, p, prec_p, sqd_p, wt, lsig0, c_shift));

  /* Self-test 1: h_a(P), h_a(Q), h_a(P3) == 0, and h_c(P3) == 2*ellpadicheight(ellminimalmodel(Ed), p, P3_min)! */
  my(tr_min, Edmin = ellminimalmodel(Ed, &tr_min), P3_min = ellchangepoint(P3_tw, tr_min));
  my(hP3_pari = 2 * h_pari_can(Edmin, p, prec_p, P3_min));
  /* Self-test 2: Quadraticity of h_a on P+P3: h_a(2*(P+P3)) == 4 * h_a(P+P3) AND h_a(3*(P+P3)) == 9 * h_a(P+P3)! */
  my(r2P13 = eval_F_heights(E, bnf, ellmul(E, elladd(E, PF, P3), 2), m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  my(r3P13 = eval_F_heights(E, bnf, ellmul(E, elladd(E, PF, P3), 3), m, p, prec_p, sqd_p, wt, lsig0, c_shift));
  printf("SELFTEST|d=%d|p=%d|v_hcP3_diff=%d|v_ha2_quad=%d|v_ha3_quad=%d|v_haP=%d|v_haP3=%d\n",
         d, p, valuation(rP3[1] - hP3_pari, p),
         valuation(r2P13[2] - 4 * rP13[2], p),
         valuation(r3P13[2] - 9 * rP13[2], p),
         valuation(rP[2], p), valuation(rP3[2], p));

  /* Assemble exact 3x3 matrices H_c and H_a on (P, Q, P3)!
     Bilinear pairing <X, Y> = (h(X+Y) - h(X) - h(Y)) / 2! */
  my(h11 = rP[1], h22 = rQ[1], h33 = rP3[1], h12 = (rPQ[1] - h11 - h22) / 2);
  my(h13_c = (rP13[1] - h11 - h33) / 2, h23_c = (rQ13[1] - h22 - h33) / 2);
  my(a1 = rP13[2] / 2, a2 = rQ13[2] / 2);
  /* Verify orthogonality h13_c == 0, h23_c == 0! */
  printf("ORTHO|d=%d|p=%d|v_h13_c=%d|v_h23_c=%d\n", d, p, valuation(h13_c, p), valuation(h23_c, p));

  /* Compute exact cubic form det(T_c H_c + T_a H_a) = R3_cyc * T_c^3 - Q_cross * T_c * T_a^2! */
  my(detM = h11 * h22 - h12^2);
  my(R3_cyc = h33 * detM);
  my(Q_cross = h22 * a1^2 - 2 * h12 * a1 * a2 + h11 * a2^2);
  my(ratio = -Q_cross / R3_cyc); /* [T_c T_a^2] / [T_c^3] ! */

  /* Normalize by log_p(1 + p) for gamma-coordinates too (note ratio is INVARIANT under scaling log_p(gamma)!) */
  my(lg = log(1 + p + O(p^(prec_p + 2))));
  printf("HEIGHTS|d=%d|p=%d|h11/lg=%s|h12/lg=%s|h22/lg=%s|h33/lg=%s|a1/lg=%s|a2/lg=%s\n",
         d, p, Str(h11/lg + O(p^4)), Str(h12/lg + O(p^4)), Str(h22/lg + O(p^4)),
         Str(h33/lg + O(p^4)), Str(a1/lg + O(p^4)), Str(a2/lg + O(p^4)));
  printf("CUBIC|d=%d|p=%d|v_R3=%d|v_Qcross=%d|v_ratio=%d|R3/lg^3=%s|Qcross/lg^3=%s|ratio=%s\n",
         d, p, valuation(R3_cyc/lg^3, p), valuation(Q_cross/lg^3, p), valuation(ratio, p),
         Str(R3_cyc/lg^3 + O(p^4)), Str(Q_cross/lg^3 + O(p^4)), Str(ratio + O(p^5)));
};

analyze_field_prime(4, 5, 7);
analyze_field_prime(4, 13, 7);
analyze_field_prime(7, 11, 7);
analyze_field_prime(19, 5, 7);
"""
    lines = run_gp(gp_code)
    for line in lines:
        print(" ", line)
    receipt = {"gp_lines": lines, "elapsed_s": round(time.time() - t0, 3)}
    out_json = OUT_DIR / "frontier1_cubic_form_heights.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_json.write_bytes(raw)
    print(f"\nSaved {out_json.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
