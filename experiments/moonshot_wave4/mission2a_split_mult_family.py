"""
Grand Prix Wave 4 - Mission 2A:
Deep Split-Multiplicative Family Probe:
  Part 1: Verify exact Mazur-Tate-Teitelbaum splitting
            s_2^{MTT} = 1 / (u^2 * L_p) + (E_2(q_p) - u^2 * b_2) / (12 * u^2)
          to O(p^8) across 10 split-multiplicative rank-2 curves (7 prime-conductor + 3 small-prime composite).
  Part 2: Exact integer Mazur-Tate moments c_0..c_6 up to Layer 6 (mod 5^5 = 3125) on 1615a1/5
          and Layer 5 (mod 7^4 = 2401) on 1141a1/7 and 2023b1/7:
            - Tests whether c_3 == (BSD factor) * L_{gamma,p} * R_{gamma,p} holds to ALL orders mod p^5 / p^4
              (probing for any O(p^2), O(p^3), O(p^4) height/curvature correction!),
            - Tests the exact functional equation c_4 = ((+-lambda_M - 3)/2) * c_3 and c_6 rigidity,
            - Extracts the first genuinely free higher Taylor invariant a_tilde_5 mod p^4/p^5!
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
check_s2_mtt(lbl, ainvs, P, Q, p) = {
  my(E = ellinit(ainvs), gr = ellglobalred(E), N = gr[1], tam = gr[3], cinf = if(E.disc > 0, 2, 1));
  my(Ep = ellinit(ainvs, p + O(p^10)));
  my(tate = Ep.tate, u2 = tate[1], q = tate[3], L = tate[5]);
  my(ordq = valuation(q, p));
  my(hP = ellpadicheight(E, p, 9, P), hQ = ellpadicheight(E, p, 9, Q), hPQ = ellpadicheight(E, p, 9, P, Q));
  my(R = ellpadicregulator(E, p, 9, [P, Q]));
  my(d0 = hP[1]*hQ[1] - hPQ[1]^2);
  my(d1 = hP[1]*hQ[2] + hP[2]*hQ[1] - 2*hPQ[1]*hPQ[2]);
  my(d2 = hP[2]*hQ[2] - hPQ[2]^2);
  my(x_solved = (R - d0) / d1);
  my(E2 = 1 - 24 * sum(n = 1, 10, n * q^n / (1 - q^n)));
  my(s2_MTT = 1 / (u2 * L) + (E2 - u2 * E.b2) / (12 * u2));
  my(pP = hP[1] + s2_MTT * hP[2], pQ = hQ[1] + s2_MTT * hQ[2], pPQ = hPQ[1] + s2_MTT * hPQ[2]);
  my(R_recon = pP * pQ - pPQ^2);
  my(lg = log(1 + p + O(p^10)));
  my(L_g = L / lg, R_g = R / lg^2);
  printf("S2MTT|%s|N=%d|p=%d|cinf=%d|tam=%d|ordq=%d|v_detH2=%d|v_s2diff=%d|v_Rdiff=%d|v_L=%d|v_R=%d|LR_modp=%d\n",
         lbl, N, p, cinf, tam, ordq, valuation(d2, p), valuation(x_solved - s2_MTT, p),
         valuation(R - R_recon, p), valuation(L_g, p), valuation(R_g, p),
         lift(truncate(L_g * R_g + O(p^2))) % p);
};

check_s2_mtt("389a1",  [0, 1, 1, -2, 0],     [0, 0],    [1, 0],     389);
check_s2_mtt("433a1",  [1, 0, 0, 0, 1],      [0, 1],    [-1, 1],    433);
check_s2_mtt("563a1",  [1, 1, 1, -15, 16],   [2, -2],   [4, 4],     563);
check_s2_mtt("571b1",  [0, 1, 1, -4, 2],     [1, 0],    [0, 1],     571);
check_s2_mtt("643a1",  [1, 0, 0, -4, 3],     [1, 0],    [2, 1],     643);
check_s2_mtt("997b1",  [0, -1, 1, -5, -3],   [-1, 0],   [-3/4,-3/8],997);
check_s2_mtt("1613a1", [0, 1, 1, -3, 0],     [0, 0],    [-2, 1],    1613);
check_s2_mtt("1615a1", [1, 0, 0, -215, 1192],[9, -2],   [-1, 38],   5);
check_s2_mtt("1141a1", [1, 0, 0, -27, 94],   [9, 20],   [23, 97],   7);
check_s2_mtt("2023b1", [1, -1, 1, -12, 0],   [-2, 4],   [12, 32],   7);

/* Part 2: Exact higher-layer Mazur-Tate moments c_0..c_6 mod p^(n-1) for small split-mult primes p=5,7! */
probe_deep_mt(lbl, ainvs, P, Q, p, n_layer) = {
  my(E = ellinit(ainvs), gr = ellglobalred(E), N = gr[1], tam = gr[3], cinf = if(E.disc > 0, 2, 1));
  my(M_cond = N / p);
  my(Ep = ellinit(ainvs, p + O(p^(n_layer + 5))));
  my(q = Ep.tate[3], ordq = valuation(q, p), L = Ep.tate[5]);
  my(R = ellpadicregulator(E, p, n_layer + 4, [P, Q]));
  my(lg = log(1 + p + O(p^(n_layer + 5))));
  my(L_g = L / lg, R_g = R / lg^2);
  my(lam_M = log(M_cond + O(p^(n_layer + 5))) / lg);

  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  my(m = p^n_layer, Qmod = p^(n_layer - 1));
  my(g_step = Mod(1 + p, m)^(p - 1));
  my(lg_g = log(lift(g_step) + O(p^(n_layer + 1))) / p);
  my(inv_lg_g = lift(truncate(1 / lg_g + O(p^(n_layer - 1)))) % Qmod);

  my(bins = vector(Qmod));
  for(b = 1, (m - 1) / 2,
    if(b % p == 0, next);
    my(val = 2 * Dden * mseval(M, s, [oo, b/m]));
    if(val == 0, next);
    my(u = lift(Mod(b, m)^(p - 1)));
    my(lg_u = lift(truncate(log(u + O(p^(n_layer + 1))) / p + O(p^(n_layer - 1)))) % Qmod);
    my(j = (lg_u * inv_lg_g) % Qmod);
    bins[1 + j] += val;
  );
  my(invD = lift(Mod(Dden, Qmod)^(-1)));
  my(cs = vector(7));
  for(k = 0, 6,
    my(acc = 0);
    for(j = 0, Qmod - 1,
      if(bins[1 + j] == 0, next);
      acc = (acc + (binomial(j, k) % Qmod) * (bins[1 + j] % Qmod)) % Qmod;
    );
    cs[k + 1] = (acc * invD) % Qmod;
  );
  /* Note: local Tamagawa number at p is c_p = ordq; Tam_away = tam / ordq!
     Check exact BSD factor: c3_conn vs cinf * (tam / ordq) * L_g * R_g AND vs tam * L_g * R_g! */
  my(tam_away = tam / ordq);
  my(bsd_base = cinf * tam_away * L_g * R_g);
  my(pred_c3 = lift(truncate(bsd_base + O(p^(n_layer)))) % Qmod);
  my(pred_c3_full = lift(truncate(tam_away * L_g * R_g + O(p^(n_layer)))) % Qmod);
  my(pred_c3_tam = lift(truncate(cinf * tam * L_g * R_g + O(p^(n_layer)))) % Qmod);
  my(pred_c3_neg = (-pred_c3) % Qmod);

  /* Check functional equation on c4: try both (+lam_M - 3)/2 * c3 and (-lam_M - 3)/2 * c3 mod Qmod! */
  my(lam_mod = lift(truncate(lam_M + O(p^(n_layer)))) % Qmod);
  my(inv2 = (Qmod + 1) / 2);
  my(c3 = cs[4], c4 = cs[5], c5 = cs[6], c6 = cs[7]);
  my(c4_plus  = (((lam_mod - 3) * inv2) % Qmod * c3) % Qmod);
  my(c4_minus = (((-lam_mod - 3) * inv2) % Qmod * c3) % Qmod);

  /* Check symmetric oddness in z = log(1+T) using exact p-adic series (tracks 1/5! cleanly!) */
  my(s_sgn = if(c4 == c4_plus, -1, if(c4 == c4_minus, 1, 0)));
  my(Tser = exp('z + O('z^7)) - 1);
  my(e_pad = O(p^(n_layer - 1)));
  my(Lp_ser = (c3 + e_pad)*Tser^3 + (c4 + e_pad)*Tser^4 + (c5 + e_pad)*Tser^5 + (c6 + e_pad)*Tser^6);
  my(F_ser = exp(s_sgn * (lam_M / 2) * 'z + O('z^7)) * Lp_ser);
  my(a3_z = polcoef(F_ser, 3), a4_z = polcoef(F_ser, 4));
  my(a5_z = polcoef(F_ser, 5), a6_z = polcoef(F_ser, 6));

  printf("DEEPMT|%s|p=%d|n=%d|Q=%d|cinf=%d|tam=%d|ordq=%d|M=%d|c0=%d|c1=%d|c2=%d|c3=%d|pred_cinf_tamaway=%d|pred_tamaway=%d|pred_cinf_tam=%d|c4=%d|c4_plus=%d|c4_minus=%d|s_sgn=%d|c5=%d|c6=%d|a3z=%s|a4z=%s|a5z=%s|a6z=%s\n",
         lbl, p, n_layer, Qmod, cinf, tam, ordq, M_cond,
         cs[1], cs[2], cs[3], c3, pred_c3, pred_c3_full, pred_c3_tam,
         c4, c4_plus, c4_minus, s_sgn, c5, c6, Str(a3_z), Str(a4_z), Str(a5_z), Str(a6_z));
};

probe_deep_mt("1615a1", [1, 0, 0, -215, 1192], [9, -2],  [-1, 38], 5, 6);
probe_deep_mt("1141a1", [1, 0, 0, -27, 94],    [9, 20],  [23, 97], 7, 5);
probe_deep_mt("2023b1", [1, -1, 1, -12, 0],    [-2, 4],  [12, 32], 7, 5);
"""
    lines = run_gp(gp_code, timeout=85)
    for l in lines:
        print(" ", l)
    out = {"gp_lines": lines, "elapsed_s": round(time.time() - t0, 3)}
    out_path = OUT_DIR / "mission2a_split_mult_family.json"
    raw = (json.dumps(out, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"\nSaved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
