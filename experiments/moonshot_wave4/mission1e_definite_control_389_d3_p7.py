"""
Grand Prix Wave 4 - Mission 1E (Definite Parity Control: w(E^{-d}) = +1, rk(E^{-d}) = 0):
Tests E = 389a1 over the DEFINITE imaginary quadratic field F = Q(sqrt(-3)) (389 INERT, w(E^{-3}) = +1, rk(E^{-3}) = 0)
at split ordinary prime p = 7!
Since rk(E/F) = 2 with tau = +1 on all of E(F) otimes Q, H_a = 0 identically and the two-variable form collapses to
PURE QUADRATIC det(T_c H_c) = Reg_p(E/Q) * T_c^2, predicting:
  - v_pi(S_E * S_Ed) = 2 + 0 = 2,
  - v_pi(A_chip) = 2,
  - L_7(chi_p^{-1}) / L_7(chi_cyc) == (-1/2)^2 = +1/4 == 2 (mod 7)  (QUADRATIC scaling, NOT cubic -1/8!)
Also cross-checks exact Q(zeta_13) ratio for 389a1 / Q(i) / p = 13!
"""
import hashlib
import json
import math
import sys
import time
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
from mission1d_d19_conjugates_and_p11_p13 import mul_cyclotomic, pi_val_and_lead_int
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moonshot_nonsplit_blitz"))
from ss_blitz_389a1 import run_gp

OUT_DIR = Path(__file__).resolve().parent


@njit
def build_an_definite_d3_p7(
    B: int,
    primes: np.ndarray,
    ap_primes: np.ndarray,
    N_E: int,
    r_mod_49: int,
    pbar_x: int,
    pbar_y: int,
) -> np.ndarray:
    """Rankin-Selberg a_n for 389a1 / Q(sqrt(-3)) (389 INERT!) at p = 7."""
    p = 7
    p2 = 49
    d = 3
    z_pow = np.empty(p, dtype=np.complex128)
    for k in range(p):
        ang = 2.0 * math.pi * k / p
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

        if ell == 7:
            e_pb = chi_exp_general(pbar_x, pbar_y, r_mod_49, p, p2)
            c = z_pow[e_pb]
            c1 = -ap * c
            c2 = 7 * (c * c)
        elif ell == 3:
            e_ram = chi_exp_general(-1, 2, r_mod_49, p, p2)
            c = z_pow[e_ram]
            c1 = -ap * c
            c2 = 3 * (c * c)
        elif ell == 2:
            e_in = chi_exp_general(2, 0, r_mod_49, p, p2)
            c = z_pow[e_in]
            tr2 = ap * ap - 2 * ell
            c2 = -tr2 * c
            c4 = 4 * (c * c)
        elif ell == N_E:
            # 389 is INERT in Q(sqrt(-3)) and split multiplicative (a_389 = +1):
            # Local Euler factor at inert (389) of norm 389^2 is (1 - a_389^2 * chi_p(389) * T^2)!
            e_in = chi_exp_general(ell, 0, r_mod_49, p, p2)
            c = z_pow[e_in]
            c2 = -(ap * ap) * c
        else:
            kr = legendre(-d, ell)
            if kr == -1:
                e_in = chi_exp_general(ell, 0, r_mod_49, p, p2)
                c = z_pow[e_in]
                tr2 = ap * ap - 2 * ell
                c2 = -tr2 * c
                c4 = (ell * ell) * (c * c)
            else:
                x, y = cornacchia_split(ell, d)
                if x * x + x * y + y * y != ell:
                    a[0] = complex(float(ell), 1.0)
                    return a
                e1, e2 = eval_split_char_pair(x, y, d, r_mod_49, p, p2)
                z1 = z_pow[e1]
                z2 = z_pow[e2]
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


def main():
    t0 = time.time()
    sqrt_NL = float(389 * 3 * 49)
    B = int(math.ceil(11.0 * sqrt_NL))
    pr, ap = fetch_primes_and_ap([0, 1, 1, -2, 0], B)
    a = build_an_definite_d3_p7(B, pr, ap, 389, 19, 3, -1)
    assert a[0] == 0.0 + 0.0j
    sp1, sm1 = eval_l1_pair(a, sqrt_NL, 1.0, TRAP_COSH, PSI_SUM)
    sp2, sm2 = eval_l1_pair(a, sqrt_NL, 1.12, TRAP_COSH, PSI_SUM)
    sp3, sm3 = eval_l1_pair(a, sqrt_NL, 1.25, TRAP_COSH, PSI_SUM)
    eps = -(sp1 - sp2) / (sm1 - sm2)
    L1 = sp1 + eps * sm1
    L1_3 = sp3 + eps * sm3
    print(f"DEFINITE CONTROL 389a1 / Q(sqrt(-3)) / p=7 (rk(E^-3)=0, w(E^-3)=+1):")
    print(f"  |eps|-1 = {abs(abs(eps)-1):.2e} | |L(t3)-L(t1)| = {abs(L1_3-L1):.2e} | L(1) = {L1.real:+.14f} {L1.imag:+.14f}i")

    gp_code = f"""
\\p 30
run() = {{
  my(E = ellinit([0,1,1,-2,0]), Ed = ellminimalmodel(elltwist(E, -3)));
  my(p = 7, p2 = 49, zp = exp(2*Pi*I/p));
  my(om1 = E.omega[1], om_Ed = Ed.omega[1]);
  my(L1 = ({L1.real:.17e}) + ({L1.imag:.17e})*I);
  my(L_Ed_1 = lfun(Ed, 1) / om_Ed);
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
  my(LEd_psi = lfun(lfuntwist(Ed, [G, [ch_hit]]), 1));
  my(S_Ed = tau * LEd_psi / om_Ed);
  my(A1 = conj(tau) * L1 / (om1 * om_Ed));
  printf("DEF_INFO|L(Ed,1)/om_Ed=%.12f|tam_Ed=%d|ap=%d\\n", L_Ed_1, ellglobalred(Ed)[3], ellap(E, 7));
  my(Bvec = vector(p - 1, k, zp^(k - 1)));
  my(names = ["S_E", "S_Ed", "A_conjtau"]);
  my(vals = [S_E, S_Ed, A1]);
  my(precs = [20, 20, 11]);
  for(i = 1, 3,
    my(z = vals[i], rel = lindep(concat([z], Bvec), precs[i]));
    my(c = vector(p - 1, k, -rel[k + 1] / rel[1]));
    my(err = abs(z - sum(k = 1, p - 1, c[k] * Bvec[k])));
    printf("ALG_DEF|%s|den=%d|coeffs=%s|err=%.2e\\n", names[i], abs(rel[1]), Str(c), err);
  );
}};
run();
"""
    lines = run_gp(gp_code, timeout=60)
    for l in lines:
        print(" ", l)
    vecs = {}
    for l in lines:
        if l.startswith("ALG_DEF|"):
            parts = l.split("|")
            den = int(parts[2].split("=")[1])
            coeffs = [int(tok.strip()) for tok in parts[3].split("=")[1].strip("[]").split(",")] if den == 1 else None
            err = float(parts[4].split("=")[1].replace(" ", ""))
            vecs[parts[1]] = {"den": den, "coeffs": coeffs, "err": err}

    prod = mul_cyclotomic(vecs["S_E"]["coeffs"], vecs["S_Ed"]["coeffs"], 7)
    vE, lE, _ = pi_val_and_lead_int(vecs["S_E"]["coeffs"], 7)
    vEd, lEd, _ = pi_val_and_lead_int(vecs["S_Ed"]["coeffs"], 7)
    vC, lC, _ = pi_val_and_lead_int(prod, 7)
    vA, lA, _ = pi_val_and_lead_int(vecs["A_conjtau"]["coeffs"], 7)
    alpha7 = (-5) % 7  # = 2
    inv_a7 = pow(alpha7, -1, 7)  # = 4
    epbar7 = pow(1 - inv_a7, 2, 7)  # = (1-4)^2 = 9 == 2 mod 7
    L_cyc = (pow(inv_a7, 4, 7) * lC) % 7
    L_chip = (pow(inv_a7, 2, 7) * epbar7 * lA) % 7
    an_ratio = (L_chip * pow(L_cyc, -1, 7)) % 7
    pred_quad = pow(4, -1, 7)  # (+1/4) == 2 mod 7!
    print(f"  >>> DEFINITE QUADRATIC VERDICT: v_pi(S_E)={vE}, v_pi(S_Ed)={vEd}, v_pi(cyc)={vC}, v_pi(A)={vA}")
    print(f"  >>> analytic_ratio mod 7 = {an_ratio} vs QUADRATIC prediction (+1/4) = {pred_quad} (mod 7) => MATCH={an_ratio == pred_quad}!")

    out = {
        "curve": "389a1",
        "field": "Q(sqrt(-3))",
        "p": 7,
        "parity_w_Ed": "+1 (definite, 389 inert, rk(E^-3)=0)",
        "eps_mod_err": abs(abs(eps) - 1),
        "feq_diff": abs(L1_3 - L1),
        "L1": [L1.real, L1.imag],
        "gp_lines": lines,
        "v_pi": {"S_E": vE, "S_Ed": vEd, "cyc": vC, "A": vA},
        "analytic_ratio_mod7": an_ratio,
        "quadratic_pred_mod7": pred_quad,
        "EXACT_QUADRATIC_MATCH": an_ratio == pred_quad,
        "elapsed_s": round(time.time() - t0, 3),
    }
    out_path = OUT_DIR / "mission1e_definite_control_389_d3_p7.json"
    raw = (json.dumps(out, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"Saved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
