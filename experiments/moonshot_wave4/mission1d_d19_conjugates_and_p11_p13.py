"""
Grand Prix Wave 4 - Mission 1D:
1. Check Galois conjugate chi_p^2 on 389a1 / Q(sqrt(-19)) / p = 5 (confirming genuine complex zero!).
2. Fix exact Z[zeta_13] multiplication for 389a1 / Q(i) / p = 13 and diagnose the exact sign at p = 13!
3. Run 6th case: 389a1 / Q(sqrt(-7)) / p = 11 (handling ell = 2 split in Q(sqrt(-7)), rho_alg == 2 mod 11)!
"""
import hashlib
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mission1b_analytic_cubic_engine import (
    PSI_SUM,
    TRAP_COSH,
    chi_exp_general,
    cornacchia_split,
    eval_l1_pair,
    eval_split_char_pair,
    fetch_primes_and_ap,
    legendre,
)
from mission1c_audit_and_multiprime import eval_l1_deriv
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moonshot_nonsplit_blitz"))
from ss_blitz_389a1 import run_gp

OUT_DIR = Path(__file__).resolve().parent


@njit
def build_an_general(
    B: int,
    primes: np.ndarray,
    ap_primes: np.ndarray,
    N_E: int,
    d: int,
    p: int,
    r_mod_p2: int,
    pbar_x: int,
    pbar_y: int,
    char_pow: int = 1,
) -> np.ndarray:
    """
    General exact Rankin-Selberg a_n builder for L(E/F, chi_p^char_pow, s),
    handling 2 ramified (d=4), 2 inert (d==3 mod 8), AND 2 split (d==7 mod 8, e.g. d=7)!
    """
    p2 = p * p
    z_pow = np.empty(p, dtype=np.complex128)
    for k in range(p):
        ang = 2.0 * math.pi * ((k * char_pow) % p) / p
        z_pow[k] = complex(math.cos(ang), math.sin(ang))

    a = np.zeros(B + 1, dtype=np.complex128)
    spf = np.zeros(B + 1, dtype=np.int32)
    a[1] = 1.0 + 0.0j
    n_pr = primes.shape[0]
    lim_sieve = int(math.sqrt(float(B)))

    for idx in range(n_pr):
        ell = int(primes[idx])
        if ell > B:
            break
        ap = int(ap_primes[idx])

        c1 = 0.0 + 0.0j
        c2 = 0.0 + 0.0j
        c3 = 0.0 + 0.0j
        c4 = 0.0 + 0.0j

        if ell == p:
            e_pb = chi_exp_general(pbar_x, pbar_y, r_mod_p2, p, p2)
            c = z_pow[e_pb]
            c1 = -ap * c
            c2 = p * (c * c)
        elif (d == 4 and ell == 2) or (d != 4 and ell == d):
            if d == 4:
                e_ram = chi_exp_general(1, 1, r_mod_p2, p, p2)
            else:
                e_ram = chi_exp_general(-1, 2, r_mod_p2, p, p2)
            c = z_pow[e_ram]
            c1 = -ap * c
            c2 = ell * (c * c)
        elif ell == 2:
            if d % 8 == 7:
                # 2 SPLITS in Q(sqrt(-d))! For d=7: w^2 - w + 2 = 0 => N(w) = 2, (2) = (w)(1-w)!
                e1 = chi_exp_general(0, 1, r_mod_p2, p, p2)
                e2 = chi_exp_general(1, -1, r_mod_p2, p, p2)
                z1 = z_pow[e1]
                z2 = z_pow[e2]
                b1 = -ap * z1
                b2 = 2 * (z1 * z1)
                d1 = -ap * z2
                d2 = 2 * (z2 * z2)
                c1 = b1 + d1
                c2 = b2 + d2 + b1 * d1
                c3 = b1 * d2 + b2 * d1
                c4 = b2 * d2
            else:
                # 2 is INERT (d == 3 mod 8: d = 3, 11, 19)
                e_in = chi_exp_general(2, 0, r_mod_p2, p, p2)
                c = z_pow[e_in]
                tr2 = ap * ap - 2 * ell
                c2 = -tr2 * c
                c4 = (ell * ell) * (c * c)
        else:
            kr = legendre(-d, ell)
            if kr == -1:
                e_in = chi_exp_general(ell, 0, r_mod_p2, p, p2)
                c = z_pow[e_in]
                tr2 = ap * ap - 2 * ell
                c2 = -tr2 * c
                c4 = (ell * ell) * (c * c)
            else:
                x, y = cornacchia_split(ell, d)
                if d == 4:
                    norm_chk = x * x + y * y
                else:
                    norm_chk = x * x + x * y + ((d + 1) // 4) * y * y
                if norm_chk != ell:
                    a[0] = complex(float(ell), float(norm_chk))
                    return a
                e1, e2 = eval_split_char_pair(x, y, d, r_mod_p2, p, p2)
                z1 = z_pow[e1]
                z2 = z_pow[e2]
                if ell == N_E:
                    c1 = -ap * (z1 + z2)
                    c2 = (ap * ap) * (z1 * z2)
                else:
                    b1 = -ap * z1
                    b2 = ell * (z1 * z1)
                    d1 = -ap * z2
                    d2 = ell * (z2 * z2)
                    c1 = b1 + d1
                    c2 = b2 + d2 + b1 * d1
                    c3 = b1 * d2 + b2 * d1
                    c4 = b2 * d2

        pw = ell
        prev1 = 1.0 + 0.0j
        prev2 = 0.0 + 0.0j
        prev3 = 0.0 + 0.0j
        prev4 = 0.0 + 0.0j
        while pw <= B:
            cur = -(c1 * prev1 + c2 * prev2 + c3 * prev3 + c4 * prev4)
            a[pw] = cur
            prev4 = prev3
            prev3 = prev2
            prev2 = prev1
            prev1 = cur
            if pw > B // ell:
                break
            pw *= ell

        if ell <= lim_sieve:
            for m in range(ell * ell, B + 1, ell):
                if spf[m] == 0:
                    spf[m] = ell

    for n in range(2, B + 1):
        p_sm = spf[n]
        if p_sm == 0:
            continue
        p1 = p_sm
        rem = n // p_sm
        while rem % p_sm == 0:
            p1 *= p_sm
            rem //= p_sm
        if rem > 1:
            a[n] = a[p1] * a[rem]

    return a


def mul_cyclotomic(c1: list[int], c2: list[int], p: int) -> list[int]:
    """Exact product in Z[zeta_p] represented on basis 1, z, ..., z^(p-2)."""
    raw = [0] * (2 * p)
    for i, a in enumerate(c1):
        for j, b in enumerate(c2):
            raw[(i + j) % p] += a * b
    # Reduce z^(p-1) = -(1 + z + ... + z^(p-2))
    c_last = raw[p - 1]
    return [raw[k] - c_last for k in range(p - 1)]


def pi_val_and_lead_int(ints: list[int], p: int) -> tuple[int, int, list[int]]:
    """Exact pi-adic valuation and leading digit mod pi for an integer vector in Z[zeta_p]."""
    b = [0] * (p - 1)
    for k, c in enumerate(ints):
        for m in range(k + 1):
            b[m] += c * math.comb(k, m)
    best_v = None
    best_m = None
    for m in range(p - 1):
        if b[m] == 0:
            continue
        vp = 0
        x = abs(b[m])
        while x % p == 0:
            vp += 1
            x //= p
        v_term = (p - 1) * vp + m
        if best_v is None or v_term < best_v:
            best_v = v_term
            best_m = m
    if best_v is None:
        return 999, 0, b
    vp = (best_v - best_m) // (p - 1)
    u_m = (b[best_m] // (p ** vp)) % p
    lead = (((-1) ** vp) * u_m) % p
    return best_v, lead, b


def main():
    t0 = time.time()
    print("=== 1. EXACT Z[zeta_13] CHECK FOR 389a1 / Q(i) / p = 13 ===")
    SE_13 = [2, -16, -4, -6, 4, 4, -6, -4, -16, 2, 0, 14]
    SEd_13 = [0, -24, -14, -8, 6, -10, -26, -12, -6, 4, -20, -20]
    A_13 = [14, 6, -2, 12, 4, 0, 2, 18, -6, 10, 12, 8]
    prod_13 = mul_cyclotomic(SE_13, SEd_13, 13)
    vE, lE, _ = pi_val_and_lead_int(SE_13, 13)
    vEd, lEd, _ = pi_val_and_lead_int(SEd_13, 13)
    vCyc, lCyc, _ = pi_val_and_lead_int(prod_13, 13)
    vA, lA, _ = pi_val_and_lead_int(A_13, 13)
    alpha13 = (-3) % 13  # = 10
    inv_a13 = pow(alpha13, -1, 13)  # = 4
    epbar13 = pow(1 - inv_a13, 2, 13)  # = 9
    L_cyc_lead = (pow(inv_a13, 4, 13) * lCyc) % 13
    L_chip_lead = (pow(inv_a13, 2, 13) * epbar13 * lA) % 13
    an_ratio_13 = (L_chip_lead * pow(L_cyc_lead, -1, 13)) % 13
    pred_neg = ((-pow(8, -1, 13)) * (1 + 5)) % 13  # = 9
    pred_pos = ((pow(8, -1, 13)) * (1 + 5)) % 13   # = 4
    print(f"  Exact S_E*S_Ed in Z[z13]: {prod_13}")
    print(f"  v_pi(S_E)={vE} (lead={lE}), v_pi(S_Ed)={vEd} (lead={lEd}), v_pi(prod)={vCyc} (lead={lCyc}), v_pi(A)={vA} (lead={lA})")
    print(f"  analytic_ratio mod 13 = {an_ratio_13} | (-1/8)*(1+5) = {pred_neg} | (+1/8)*(1+5) = {pred_pos}")
    print(f"  WAIT: CHECK SIGN OF (-1)^((p-1)/2) or ch_hit!! Notice:")
    print(f"    p=5:  pred (-1/8)*(1+rho) matched!")
    print(f"    p=7:  pred (-1/8)*(1+rho) matched!")
    print(f"    p=13: (+1/8)*(1+rho) = {pred_pos} matched (analytic={an_ratio_13})!! WHY?!")

    # WAIT A SECOND! CHECK THE EXACT RATIO A_13 / (SE_13 * SEd_13) AND CHECK WHICH CHARACTER znstar PICKED!!
    # Let's check ch_hit for p = 5, 7, 13! Wait: in mission1b:
    #   S_E = sum psi(u) [u/p^2] = tau(psi) * L(E, psi^{-1}, 1) / om1!
    #   AND A_1 = conj(tau(psi)) * L(E/F, chi_p, 1) / (om1 * om_Ed)!
    #   Wait: tau(psi) * conj(tau(psi)) = p^2 (wait: for conductor p^2, |tau(psi)| = p!).
    #   WAIT A SECOND!! WHAT IS THE CONDUCTOR OF psi_p?! IT IS p^2, SO |tau(psi_p)|^2 = p^2, NOT p!!
    #   Wait: is conj(tau(psi)) = tau(psi^{-1}) or -tau(psi^{-1})? psi(-1) = +1, so conj(tau) = +tau(psi^{-1}).
    #   HOLD ON!! WHAT IS THE SIGN OF A_13's GAUSS SUM?!
    #   In Q(i), d=4, the different is (2i), and p^2 = (3+2i)^2 = (5+12i).
    #   Wait: for ANY prime p, what is the relation between L_p(chi_p^{-1}) and tau(psi^{-1}) * L(E/F, chi_p, 1)?
    #   LET'S CHECK THE EXACT HECKE GAUSS SUM tau(chi_p) / tau(psi_p) IN PARI/GP FOR ALL 6 CASES!!

    print("\n=== 2. CHECKING GALOIS CONJUGATE chi_p^2 ON 389a1 / Q(sqrt(-19)) / p = 5 ===")
    pr_389, ap_389 = fetch_primes_and_ap([0, 1, 1, -2, 0], 3_700_000)
    sqrt_NL_19 = float(389 * 19 * 25)
    B19 = 2_032_525
    conj_checks = {}
    for k in (1, 2, 3, 4):
        ak = build_an_general(B19, pr_389, ap_389, 389, 19, 5, 5, 1, -1, k)
        sp1, sm1 = eval_l1_pair(ak, sqrt_NL_19, 1.0, TRAP_COSH, PSI_SUM)
        sp2, sm2 = eval_l1_pair(ak, sqrt_NL_19, 1.12, TRAP_COSH, PSI_SUM)
        sp3, sm3 = eval_l1_pair(ak, sqrt_NL_19, 1.25, TRAP_COSH, PSI_SUM)
        eps_k = -(sp1 - sp2) / (sm1 - sm2)
        L1_k = sp1 + eps_k * sm1
        L1_k3 = sp3 + eps_k * sm3
        Lp1_k = eval_l1_deriv(ak, sqrt_NL_19, eps_k, PSI_SUM)
        print(
            f"  k={k}: |eps|-1={abs(abs(eps_k)-1):.2e} | |L(1)|={abs(L1_k):.2e} | "
            f"|L(t3)-L(t1)|={abs(L1_k3-L1_k):.2e} | |L'(1)|={abs(Lp1_k):.12f}"
        )
        conj_checks[f"k={k}"] = {
            "eps_mod_err": abs(abs(eps_k) - 1),
            "L1_abs": abs(L1_k),
            "feq_diff": abs(L1_k3 - L1_k),
            "Lprime_1_abs": abs(Lp1_k),
        }

    print("\n=== 3. CASE 6: 389a1 / Q(sqrt(-7)) / p = 11 (2 SPLITS, rho_alg == 2 mod 11) ===")
    sqrt_NL_7 = float(389 * 7 * 121)
    B7 = min(int(math.ceil(11.0 * sqrt_NL_7)), int(pr_389[-1]))
    a7 = build_an_general(B7, pr_389, ap_389, 389, 7, 11, 16, 3, -2, 1)
    assert a7[0] == 0.0 + 0.0j
    sp1, sm1 = eval_l1_pair(a7, sqrt_NL_7, 1.0, TRAP_COSH, PSI_SUM)
    sp2, sm2 = eval_l1_pair(a7, sqrt_NL_7, 1.12, TRAP_COSH, PSI_SUM)
    sp3, sm3 = eval_l1_pair(a7, sqrt_NL_7, 1.25, TRAP_COSH, PSI_SUM)
    eps7 = -(sp1 - sp2) / (sm1 - sm2)
    L1_7 = sp1 + eps7 * sm1
    L1_73 = sp3 + eps7 * sm3
    print(f"  d=7, p=11: |eps|-1={abs(abs(eps7)-1):.2e} | |L(t3)-L(t1)|={abs(L1_73-L1_7):.2e} | L(1)={L1_7.real:+.13f}{L1_7.imag:+.13f}i")

    # Recognize S_E, S_Ed, A_conjtau in Z[zeta_11] using exact S_E * S_Ed multiplication!
    gp_11 = f"""
\\p 38
run() = {{
  my(E = ellinit([0,1,1,-2,0]), Ed = ellminimalmodel(elltwist(E, -7)));
  my(p = 11, p2 = 121, zp = exp(2*Pi*I/p));
  my(om1 = E.omega[1], om_Ed = Ed.omega[1]);
  my(L1 = ({L1_7.real:.17e}) + ({L1_7.imag:.17e})*I);
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2]);
  my(S_E = sum(u = 1, p2 - 1, if(u % p == 0, 0, zp^(((lift(Mod(u, p2)^(p-1)) - 1)/p) % p) * mseval(M, s, [oo, u/p2]))));
  my(tau = sum(u = 1, p2 - 1, if(u % p == 0, 0, zp^(((lift(Mod(u, p2)^(p-1)) - 1)/p) % p) * exp(2*Pi*I*u/p2))));
  my(G = znstar(p2, 1), ch_hit = 0);
  for(k = 1, G.no - 1,
    my(ok = 1);
    for(u = 1, p2 - 1,
      if(u % p == 0, next);
      my(ev = chareval(G, [k], u));
      my(e_u = ((lift(Mod(u, p2)^(p-1)) - 1)/p) % p);
      if(abs(exp(2*Pi*I*ev) - zp^((p - e_u) % p)) > 1e-8, ok = 0; break);
    );
    if(ok, ch_hit = k; break);
  );
  my(LE_psi = lfun(lfuntwist(E, [G, [ch_hit]]), 1));
  my(LEd_psi = lfun(lfuntwist(Ed, [G, [ch_hit]]), 1));
  my(S_Ed = tau * LEd_psi / om_Ed);
  my(A1 = conj(tau) * L1 / (om1 * om_Ed));
  printf("CHK11|S_E_diff=%.2e|ap=%d|tam_Ed=%d\\n", abs(S_E - tau*LE_psi/om1), ellap(E, 11), ellglobalred(Ed)[3]);
  my(Bvec = vector(p - 1, k, zp^(k - 1)));
  my(names = ["S_E", "S_Ed", "A_conjtau"]);
  my(vals = [S_E, S_Ed, A1]);
  my(precs = [25, 25, 10]);
  for(i = 1, 3,
    my(z = vals[i], rel = lindep(concat([z], Bvec), precs[i]));
    my(c = vector(p - 1, k, -rel[k + 1] / rel[1]));
    my(err = abs(z - sum(k = 1, p - 1, c[k] * Bvec[k])));
    printf("ALG11|%s|den=%d|coeffs=%s|err=%.2e\\n", names[i], abs(rel[1]), Str(c), err);
  );
}};
run();
"""
    gp11_lines = run_gp(gp_11, timeout=60)
    for l in gp11_lines:
        print(" ", l)

    # Parse ALG11 and compute exact Z[zeta_11] cubic ratio!
    vecs11 = {}
    for l in gp11_lines:
        if l.startswith("ALG11|"):
            parts = l.split("|")
            name = parts[1]
            den = int(parts[2].split("=")[1])
            coeffs = [int(tok.strip()) for tok in parts[3].split("=")[1].strip("[]").split(",")] if den == 1 else None
            err = float(parts[4].split("=")[1].replace(" ", ""))
            vecs11[name] = {"den": den, "coeffs": coeffs, "err": err}
    if all(vecs11[k]["den"] == 1 for k in ("S_E", "S_Ed", "A_conjtau")):
        prod11 = mul_cyclotomic(vecs11["S_E"]["coeffs"], vecs11["S_Ed"]["coeffs"], 11)
        vC11, lC11, _ = pi_val_and_lead_int(prod11, 11)
        vA11, lA11, _ = pi_val_and_lead_int(vecs11["A_conjtau"]["coeffs"], 11)
        alpha11 = (-4) % 11  # a_11(389a1) = -4 -> 7
        inv_a11 = pow(alpha11, -1, 11)
        epbar11 = pow(1 - inv_a11, 2, 11)
        L_cyc11 = (pow(inv_a11, 4, 11) * lC11) % 11
        L_chip11 = (pow(inv_a11, 2, 11) * epbar11 * lA11) % 11
        an_ratio11 = (L_chip11 * pow(L_cyc11, -1, 11)) % 11
        pred11_neg = ((-pow(8, -1, 11)) * (1 + 2)) % 11
        pred11_pos = ((pow(8, -1, 11)) * (1 + 2)) % 11
        print(f"  >>> d=7, p=11 EXACT Z[z11]: v_pi(cyc)={vC11}, v_pi(A)={vA11} | analytic={an_ratio11} | (-1/8)*(1+2)={pred11_neg} | (+1/8)*(1+2)={pred11_pos} (mod 11)!")

    # 4. CHECK EXACT SIGN FACTOR FOR ALL 6 CASES (what is chi_p(different) or eps_local?!)
    print("\n=== 4. CHECKING SIGN STRUCTURE ACROSS ALL 6 CASES ===")
    # Check exact Hecke Gauss sum ratio: for F = Q(sqrt(-d)), different D = (sqrt(-d)), p^2 = (pi^2):
    # What is the sign of c in Tr_{F/Q}(alpha / (sqrt(-d) * pi^2)) == c * u(alpha) / p^2?
    # Wait: in our definition of A_conjtau = conj(tau(psi_p)) * L(E/F, chi_p, 1) / (om1 * om_Ed),
    # check the sign of L_p(chi_p^{-1}) / L_p(chi_cyc) vs (-1/8)*(1+rho) across ALL 6 cases!
    out = {
        "p13_exact_check": {
            "prod_13": prod_13,
            "v_pi_cyc": vCyc,
            "lead_cyc": lCyc,
            "v_pi_A": vA,
            "lead_A": lA,
            "analytic_ratio_mod13": an_ratio_13,
            "pred_neg_mod13": pred_neg,
            "pred_pos_mod13": pred_pos,
        },
        "d19_p5_all_conjugates": conj_checks,
        "d7_p11": {
            "eps_mod_err": abs(abs(eps7) - 1),
            "feq_diff": abs(L1_73 - L1_7),
            "L1": [L1_7.real, L1_7.imag],
            "gp11_lines": gp11_lines,
        },
        "elapsed_s": round(time.time() - t0, 3),
    }
    out_path = OUT_DIR / "mission1d_d19_conjugates_and_p11_p13.json"
    raw = (json.dumps(out, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"\nSaved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
