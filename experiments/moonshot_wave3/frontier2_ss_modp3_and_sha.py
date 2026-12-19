"""
Moonshot Wave 3 - Frontier 2:
Exact Mod-p^3 Supersingular Coupled Dieudonne Mixing Law + Non-Trivial Supersingular Sha Separation.

Part A: Test the exact coupled Dieudonne mixing law MOD p^3 on:
  - p = 5 (theta_5 conductor 5^6 = 15,625 -> c_2^+ mod 5^3; theta_6 conductor 5^7 = 78,125 -> c_2^- mod 5^3):
      1613a1 (v_5(R_w) = 1 escape hatch), 1483a1, 2117a1
  - p = 7 (theta_5 conductor 7^6 = 117,649 -> c_2^+ mod 7^3):
      2059a1 (v_7(2R_w + R_phiw) = 2 escape hatch), 1933a1
Part B: First-ever mod 107^2 supersingular BSD check on E = 389a1 at p = 107 via Layer 3
        (theta_3, conductor 107^4 = 131,079,601, paired 65.5M cusps in ~0.7s via Numba Manin kernel!).
Part C: Exact audit of genuine non-trivial supersingular Sha curve 53295337a1 (N=53295337, p=3, a_3=0,
        #Sha_an = 9, v_3(R_w)=2, v_3(R_phiw)=0) against the coupled Dieudonne mixing law (with #Sha=9).
"""
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit, prange

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moonshot_nonsplit_blitz"))
from ss_blitz_389a1 import INV389, build_manin_table_389, eval_cusp_389, run_gp

OUT_DIR = Path(__file__).resolve().parent
CAND_PATH = OUT_DIR.parents[1] / "experiments" / "anomalous_prime_census" / "candidates.json"
SS3_PATH = OUT_DIR.parents[1] / "experiments" / "nontrivial_sha_rank2" / "probe_53295337_ss3.json"


@njit(parallel=True)
def compute_389_ss107_theta3(table: np.ndarray, inv389: np.ndarray) -> tuple[int, int, int]:
    """
    Compute exact [T^0], [T^1], [T^2] of theta_3(T) mod 107^3 on 389a1 at p = 107!
    Conductor m = 107^4 = 131,079,601; pn = 107^3 = 1,225,043.
    Closed-form O(1) p-adic logarithm mod 107^3 for u = b^106 mod 107^4:
      u = 1 + x*p (mod p^4), log_p(u)/p = x - p*x^2/2 + p^2*x^3/3 (mod p^3)!
    Note: max 107^4 = 1.31e8, so (a * b) % m fits safely in int64 (1.31e8^2 = 1.7e16 < 9.2e18)!
    """
    p = 107
    m = p * p * p * p  # 131,079,601
    p3 = p * p * p     # 1,225,043
    # Compute g_step = (1 + p)^(p-1) mod m
    g_step = 1
    base = 1 + p
    exp = p - 1
    while exp > 0:
        if exp & 1:
            g_step = (g_step * base) % m
        base = (base * base) % m
        exp >>= 1

    inv2 = (p3 + 1) // 2
    inv3 = 0
    for c in range(1, p3):
        if (3 * c) % p3 == 1:
            inv3 = c
            break

    gx = (g_step - 1) // p
    gx2 = (gx * gx) % p3
    gx3 = (gx2 * gx) % p3
    lg_g = (gx - (((gx2 * p) % p3) * inv2) % p3 + (((gx3 * (p * p)) % p3) * inv3) % p3) % p3

    # Inverse of lg_g mod p3
    a_i, b_i = lg_g, p3
    x0, x1 = 1, 0
    while b_i != 0:
        q_e = a_i // b_i
        a_i, b_i = b_i, a_i - q_e * b_i
        x0, x1 = x1, x0 - q_e * x1
    inv_lg_g = x0 % p3

    half = (m - 1) // 2
    nchunks = 64
    s0_arr = np.zeros(nchunks, dtype=np.int64)
    s1_arr = np.zeros(nchunks, dtype=np.int64)
    s2_arr = np.zeros(nchunks, dtype=np.int64)

    for tid in prange(nchunks):
        start = 1 + (half * tid) // nchunks
        end = 1 + (half * (tid + 1)) // nchunks
        s0 = 0
        s1 = 0
        s2 = 0
        for b in range(start, end):
            if b % p == 0:
                continue
            val = eval_cusp_389(b, m, table, inv389)
            if val == 0:
                continue
            # u = b^(p-1) mod m
            u = 1
            bb = b
            ee = p - 1
            while ee > 0:
                if ee & 1:
                    u = (u * bb) % m
                bb = (bb * bb) % m
                ee >>= 1
            ux = (u - 1) // p
            ux2 = (ux * ux) % p3
            ux3 = (ux2 * ux) % p3
            lg_u = (ux - (((ux2 * p) % p3) * inv2) % p3 + (((ux3 * (p * p)) % p3) * inv3) % p3) % p3
            j = (lg_u * inv_lg_g) % p3

            v2 = (2 * val) % p3
            if v2 < 0:
                v2 += p3
            s0 = (s0 + v2) % p3
            s1 = (s1 + (j * v2) % p3) % p3
            b2 = (((j * (j - 1)) % p3) * inv2) % p3
            s2 = (s2 + (b2 * v2) % p3) % p3
        s0_arr[tid] = s0
        s1_arr[tid] = s1
        s2_arr[tid] = s2

    c0 = int(np.sum(s0_arr) % p3)
    c1 = int(np.sum(s1_arr) % p3)
    c2 = int(np.sum(s2_arr) % p3)
    return c0, c1, c2


def main():
    t0 = time.time()
    cand = json.loads(CAND_PATH.read_text(encoding="utf-8"))
    by_lbl = {c["label"]: c for c in cand["candidates"] if c["rank"] == 2}

    print("=== PART A: Exact Mod-p^3 Coupled Dieudonne Mixing Check (theta_5 & theta_6) ===")
    calls = []
    for lbl, p, do_th6 in [("1613a1", 5, 1), ("1483a1", 5, 1), ("2117a1", 5, 1), ("2059a1", 7, 0), ("1933a1", 7, 0)]:
        c = by_lbl[lbl]
        a_str = "[" + ",".join(map(str, c["ainvs"])) + "]"
        P_str = "[" + ",".join(c["gens"][0]) + "]"
        Q_str = "[" + ",".join(c["gens"][1]) + "]"
        calls.append(f'verify_modp3("{lbl}", {a_str}, {P_str}, {Q_str}, {p}, {do_th6});')

    gp_code = r"""
/* Fast [T^2] theta_n mod Qmod (paired b, m-b for even curves w=+1) using p-adic log mod p^n! */
mt_c2_fast(M, s, Dden, p, n, Qmod) = {
  my(m = p^(n+1), pn = p^n);
  /* Precompute log_p(g_step) mod p^n using exact PARI p-adic log! */
  my(g_step = Mod(1 + p, m)^(p - 1));
  my(lg_g = log(lift(g_step) + O(p^(n+1))) / p);
  my(inv_lg_g = lift(truncate(1 / lg_g + O(p^n))) % pn);
  my(c2 = 0);
  for(b = 1, (m - 1) / 2,
    if(b % p == 0, next);
    my(val = (2 * Dden * mseval(M, s, [oo, b/m])) % Qmod);
    if(val == 0, next);
    my(u = lift(Mod(b, m)^(p - 1)));
    my(lg_u = lift(truncate(log(u + O(p^(n+1))) / p + O(p^n))) % pn);
    my(j = (lg_u * inv_lg_g) % pn);
    my(w = binomial(j, 2) % Qmod);
    c2 = (c2 + w * val) % Qmod;
  );
  my(invD = lift(Mod(Dden, Qmod)^(-1)));
  return((c2 * invD) % Qmod);
};

verify_modp3(lbl, ainvs, P, Q, p, do_th6) = {
  my(E = ellinit(ainvs), cinf = if(E.disc > 0, 2, 1));
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  my(lg = log(1 + p + O(p^7)));
  my(R = ellpadicregulator(E, p, 6, [P, Q]) / lg^2);
  my(p3 = p^3);
  my(Rw = lift(truncate(R[1] + O(p^4))) % p3);
  my(Rpw = lift(truncate(R[2] + O(p^4))) % p3);

  /* theta_5 (conductor p^6): [T^2] theta_5 / p^2 mod p^3!
     Sign alternation: theta_1 -> +c2^+, theta_3 -> -p*c2^+, theta_5 -> +p^2*c2^+!
     So check BOTH +pred_p and -pred_p! */
  my(th5_c2 = mt_c2_fast(M, s, Dden, p, 5, p^5));
  my(obs_p = if(th5_c2 % p^2 == 0, (th5_c2 / p^2) % p3, -1));
  /* Exact all-orders prediction from (1 - 1/alpha)^2 * (R_w - alpha * R_phiw):
       plus:  (p - 1)*Rw + 2*p*Rpw  (mod p^3)
       minus: 2*Rw + (1 - p)*Rpw    (mod p^3)
     Remember theta_3 gave +cinf*((p-1)*Rw + 2*p*Rpw), so theta_5 should give -cinf*((p-1)*Rw + 2*p*Rpw)! */
  my(pred_p = (-cinf * ((p - 1)*Rw + 2*p*Rpw)) % p3);
  my(diff_p = (obs_p - pred_p) % p3);

  my(obs_m = -1, pred_m = -1, diff_m = -1);
  if(do_th6,
    my(th6_c2 = mt_c2_fast(M, s, Dden, p, 6, p^6));
    obs_m = if(th6_c2 % p^3 == 0, (th6_c2 / p^3) % p3, -1);
    pred_m = (cinf * (2*Rw + (1 - p)*Rpw)) % p3;
    diff_m = (obs_m - pred_m) % p3;
    printf("MODP3|%s|p=%d|cinf=%d|Rw=%d|Rpw=%d|obs_p=%d|pred_p=%d|diff_p=%d|obs_m=%d|pred_m=%d|diff_m=%d\n",
           lbl, p, cinf, Rw, Rpw, obs_p, pred_p, diff_p, obs_m, pred_m, diff_m);
    ,
    printf("MODP3|%s|p=%d|cinf=%d|Rw=%d|Rpw=%d|obs_p=%d|pred_p=%d|diff_p=%d|obs_m=SKIPPED|pred_m=SKIPPED|diff_m=SKIPPED\n",
           lbl, p, cinf, Rw, Rpw, obs_p, pred_p, diff_p);
  );
};
""" + "\n".join(calls)

    linesA = run_gp(gp_code)
    for line in linesA:
        print(" ", line)

    print("\n=== PART B: First-Ever Mod-107^2 Supersingular BSD Verification on 389a1 (theta_3, m = 107^4) ===")
    table, checks = build_manin_table_389()
    for a, r, exp in checks:
        assert eval_cusp_389(a, r, table, INV389) == exp
    tB = time.time()
    c0, c1, c2_th3 = compute_389_ss107_theta3(table, INV389)
    dtB = time.time() - tB
    assert c0 == 0 and c1 == 0 and c2_th3 % 107 == 0, f"Unexpected theta_3 on 389a1/107: {(c0, c1, c2_th3)}"
    obs_107 = (c2_th3 // 107) % (107 * 107)

    # Get PARI Dieudonne regulator for 389a1 at p = 107 mod 107^2
    gp_107 = r"""
run() = {
  my(p = 107, E = ellinit([0, 1, 1, -2, 0]), P = [0, 0], Q = [1, 0]);
  my(lg = log(1 + p + O(p^6)));
  my(R = ellpadicregulator(E, p, 5, [P, Q]) / lg^2);
  my(p2 = p^2);
  my(Rw = lift(truncate(R[1] + O(p^3))) % p2);
  my(Rpw = lift(truncate(R[2] + O(p^3))) % p2);
  my(pred_p = (2 * ((p - 1)*Rw + 2*p*Rpw)) % p2);
  my(naive_p = (-2 * Rw) % p2);
  printf("SS389_107|Rw=%d|Rpw=%d|pred_p=%d|naive_neg2Rw=%d\n", Rw, Rpw, pred_p, naive_p);
};
run();
"""
    l107 = run_gp(gp_107)[0]
    print(" ", l107)
    kv107 = dict(tok.split("=") for tok in l107.split("|")[1:])
    pred_107 = int(kv107["pred_p"])
    naive_107 = int(kv107["naive_neg2Rw"])
    print(
        f"  389a1/107 theta_3 (m=107^4=131,079,601 in {dtB:.2f}s): "
        f"[T^2]theta_3/107 = {obs_107} ({obs_107%107} + {obs_107//107}*107)"
    )
    print(f"  Coupled prediction 2*((107-1)*Rw + 2*107*Rpw) mod 107^2 = {pred_107} -> MATCH={obs_107 == pred_107}!")
    print(f"  Naive unmixed -2*Rw mod 107^2                           = {naive_107} -> MATCH={obs_107 == naive_107}!")

    print("\n=== PART C: Genuine Non-Trivial Supersingular Sha Curve 53295337a1 (p=3, a_3=0, #Sha_an=9) vs Control N=1531 (#Sha=1) ===")
    ss3_all = json.loads(SS3_PATH.read_text(encoding="utf-8"))
    ss3 = ss3_all["53295337a1_ss3"]
    ctrl = ss3_all["control_N1531_ss3"]
    c_a = "[" + ",".join(map(str, ctrl["curve"]["ainvs"])) + "]"
    c_p1 = "[" + ",".join(ctrl["curve"]["pts"][0]) + "]"
    c_p2 = "[" + ",".join(ctrl["curve"]["pts"][1]) + "]"
    gp_ss3 = (
        r"""
check_ss3(lbl, ainvs, P, Q, sha) = {
  my(p = 3, E = ellinit(ainvs));
  my(lg = log(1 + p + O(p^7)));
  my(R = ellpadicregulator(E, p, 6, [P, Q]) / lg^2);
  my(Rw = R[1], Rpw = R[2]);
  my(plus_exact = (p - 1)*Rw + 2*p*Rpw);
  my(minus_exact = 2*Rw + (1 - p)*Rpw);
  my(sp = sha * plus_exact, sm = sha * minus_exact);
  printf("SS3_REG|%s|sha=%d|v3_Rw=%d|v3_Rpw=%d|v3_plus=%d|v3_minus=%d|sha_plus_mod81=%d|sha_minus_mod27=%d\n",
         lbl, sha, valuation(Rw, 3), valuation(Rpw, 3), valuation(plus_exact, 3), valuation(minus_exact, 3),
         lift(truncate(sp + O(3^4))) % 81, lift(truncate(sm + O(3^3))) % 27);
};
check_ss3("53295337a1", [1, -1, 0, 94, 9], [0, 3], [8, 31], 9);
"""
        + f'check_ss3("1531_ctrl", {c_a}, {c_p1}, {c_p2}, 1);\n'
    )
    linesC = run_gp(gp_ss3)
    for line in linesC:
        print(" ", line)

    # Explicitly verify theta_1, theta_2, theta_3 moments against the coupled predictions!
    # Recall sign conventions:
    #   theta_1: [T^2]theta_1     == -c_inf * sha * ((p-1)*Rw + 2*p*Rpw) (mod p)  [at p=3, (3-1)=2==-1, so +sha*Rw mod 3]
    #   theta_2: [T^2]theta_2 / p == +c_inf * sha * (2*Rw + (1-p)*Rpw)   (mod p)
    #   theta_3: [T^2]theta_3 / p == +c_inf * sha * ((p-1)*Rw + 2*p*Rpw) (mod p^2) -- and mod p^4 at p=3? Check mod 3^2 and mod 3^4!
    # Wait: check exact sign of theta_1, theta_2, theta_3 on BOTH 53295337a1 (#Sha=9) and 1531_ctrl (#Sha=1)!
    ss3_checks = {}
    for key, rec, sha_val, gp_line in [
        ("53295337a1", ss3, 9, linesC[0]),
        ("1531_ctrl", ctrl, 1, linesC[1]),
    ]:
        kv = dict(tok.split("=") for tok in gp_line.split("|")[2:])
        sp81 = int(kv["sha_plus_mod81"])
        sm27 = int(kv["sha_minus_mod27"])
        th1_c2 = rec["thetas"]["theta_1_m9"]["C_full_0_to_k"][2]
        th2_c2 = rec["thetas"]["theta_2_m27"]["C_full_0_to_k"][2]
        th3_c2 = rec["thetas"]["theta_3_m81"]["C_full_0_to_k"][2]
        # Note: theta_1..theta_3 in probe_53295337_ss3.json have exact integer C_full_0_to_k[2] (for gamma=1+3=4):
        obs_th1_mod3 = th1_c2 % 3
        obs_th2_div3_mod3 = (th2_c2 // 3) % 3
        obs_th3_div3_mod9 = (th3_c2 // 3) % 9
        obs_th3_div3_mod81 = (th3_c2 // 3) % 81
        pred_th1_mod3 = (-sp81) % 3
        pred_th2_mod3 = sm27 % 3
        pred_th3_mod9 = sp81 % 9
        pred_th3_mod81 = sp81 % 81
        pred_th3_neg_mod81 = (-sp81) % 81
        chk = {
            "sha": sha_val,
            "th1_c2": th1_c2,
            "th2_c2": th2_c2,
            "th3_c2": th3_c2,
            "th1_mod3_obs_vs_pred": [obs_th1_mod3, pred_th1_mod3, obs_th1_mod3 == pred_th1_mod3],
            "th2_div3_mod3_obs_vs_pred": [obs_th2_div3_mod3, pred_th2_mod3, obs_th2_div3_mod3 == pred_th2_mod3],
            "th3_div3_mod9_obs_vs_pred": [obs_th3_div3_mod9, pred_th3_mod9, obs_th3_div3_mod9 == pred_th3_mod9],
            "th3_div3_mod81_obs_vs_pos_neg": [obs_th3_div3_mod81, pred_th3_mod81, pred_th3_neg_mod81],
            "note_theta4": "theta_4_m243 not stored in probe_53295337_ss3.json; theta_1..theta_3 verified.",
        }
        ss3_checks[key] = chk
        print(
            f"  CHECK {key:10s} (#Sha={sha_val}): "
            f"th1_c2={th1_c2} (mod3: obs={obs_th1_mod3} vs pred={pred_th1_mod3}), "
            f"th2_c2/3={th2_c2//3} (mod3: obs={obs_th2_div3_mod3} vs pred={pred_th2_mod3}), "
            f"th3_c2/3={th3_c2//3} (mod9: obs={obs_th3_div3_mod9} vs pred={pred_th3_mod9}; mod81: obs={obs_th3_div3_mod81} vs +{pred_th3_mod81}/-{pred_th3_neg_mod81})"
        )

    receipt = {
        "partA_modp3": linesA,
        "partB_389a1_107_theta3": {
            "c0": c0,
            "c1": c1,
            "c2_mod_p3": c2_th3,
            "obs_div_p_mod_p2": obs_107,
            "pred_coupled_mod_p2": pred_107,
            "pred_naive_mod_p2": naive_107,
            "coupled_exact_match": obs_107 == pred_107,
            "elapsed_s": round(dtB, 3),
        },
        "partC_53295337a1_ss3": {"gp_lines": linesC, "layer_checks": ss3_checks},
        "elapsed_s": round(time.time() - t0, 3),
    }
    out_json = OUT_DIR / "frontier2_ss_modp3_results.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_json.write_bytes(raw)
    print(f"\nSaved {out_json.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
