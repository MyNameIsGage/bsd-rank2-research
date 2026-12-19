"""
Moonshot Wave 3 - Frontier 1C:
Exact Algebraic Z[zeta_5] / pi-adic Verification of the Non-CM Two-Variable Cubic Form
Ratio on E = 389a1 over F = Q(i) at p = 5, combining:
  - Exact algebraic cubic form det(T_c H_c + T_a H_a) from frontier1_cubic_form_heights.json
    (rho_alg = [T_c T_a^2]/[T_c^3] = 2*5 + 2*5^2 + 4*5^3 + O(5^4) == 0 mod 5)
  - Recognized Z[zeta_5] central L-values from frontier1b_analytic_cubic_389.json:
      S_E            =  2 + 6*z5 + 2*z5^2               (exact modular symbol; float resid 2.35e-38)
      S_Ed           = -2 - 4*z5 - 8*z5^2 + 4*z5^3      (float L-value resid 2.47e-18)
      A_chip_conjtau =  8 - 4*z5 + 4*z5^2 + 2*z5^3      (float Rankin-Selberg resid 6.94e-19; feq 2^-62)
"""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent


def expand_in_pi(coeffs: list[int]) -> list[int]:
    """
    Given f(z) = sum_{k=0}^{d} coeffs[k] * z^k in Z[zeta_5], substitute z = 1 + pi
    and return exact integer coefficients [b_0, b_1, b_2, b_3] of f(1 + pi) = sum b_m pi^m.
    """
    # Using Pascal's triangle
    d = len(coeffs) - 1
    out = [0] * (d + 1)
    import math
    for k, c in enumerate(coeffs):
        for m in range(k + 1):
            out[m] += c * math.comb(k, m)
    return out


def pi_val_and_lead_mod5(coeffs: list[int]) -> tuple[int, int, list[int]]:
    """
    In Z_5[zeta_5], uniformizer pi = zeta_5 - 1 satisfies 5 = u * pi^4 with u == -1 (mod pi),
    since Phi_5(1 + pi) = pi^4 + 5*pi^3 + 10*pi^2 + 10*pi + 5 = 0 => 5 == -pi^4 (mod pi^5)!
    Compute exact pi-adic valuation v_pi(f) and leading coefficient mod pi (in F_5) for v_pi <= 7!
    """
    b = expand_in_pi(coeffs)
    # Represent f = sum_{m=0}^3 b[m] * pi^m in Z_5[pi] / (pi^8) using 5 = -pi^4 - 10*pi - 10*pi^2 - 5*pi^3
    # Even simpler: convert exact integer b[m] to base 5 and substitute 5 = -pi^4 (mod pi^5) for v_pi <= 4!
    # Check v_pi <= 3 directly first:
    for m in range(4):
        if b[m] % 5 != 0:
            return m, b[m] % 5, b
    # If all b[0..3] == 0 (mod 5), use 5 == -pi^4 (mod pi^5) -> v_pi >= 4!
    lead4 = (-(b[0] // 5)) % 5
    return (4 if lead4 != 0 else 5), lead4, b


def main():
    S_E = [2, 6, 2, 0]
    S_Ed = [-2, -4, -8, 4]
    A_chip = [8, -4, 4, 2]

    v_E, lead_E, b_E = pi_val_and_lead_mod5(S_E)
    v_Ed, lead_Ed, b_Ed = pi_val_and_lead_mod5(S_Ed)
    v_chip, lead_chip, b_chip = pi_val_and_lead_mod5(A_chip)

    # Also compute exact product S_E * S_Ed in Z[zeta_5] (mod Phi_5(z) = 1 + z + z^2 + z^3 + z^4)
    prod_raw = [0] * 7
    for i, ci in enumerate(S_E):
        for j, cj in enumerate(S_Ed):
            prod_raw[i + j] += ci * cj
    # Reduce mod z^5 = 1, then mod 1+z+z^2+z^3+z^4 = 0
    red5 = [0] * 5
    for k, c in enumerate(prod_raw):
        red5[k % 5] += c
    prod_cyc = [red5[k] - red5[4] for k in range(4)]
    assert prod_cyc == [-4, -28, -52, -56], f"Unexpected product {prod_cyc}"
    v_cyc, lead_cyc, b_cyc = pi_val_and_lead_mod5(prod_cyc)

    # Ordinary p-adic interpolation factors at p = 5 on 389a1 (a_5 = -3 => alpha_5 == -3 == 2 mod 5):
    alpha5_mod5 = (-3) % 5  # = 2
    inv_alpha5 = pow(alpha5_mod5, -1, 5)  # = 3
    euler_pbar_mod5 = pow(1 - inv_alpha5, 2, 5)  # (1 - 3)^2 = 4 (mod 5)

    # Cyclotomic L_5(chi_cyc) at T_c = +pi, T_a = 0:
    #   L_5(chi_cyc) = alpha_5^(-4) * (S_E * S_Ed) == 1 * (4 * pi^3) = 4 * pi^3 (mod pi^4)
    L5_cyc_lead = (pow(inv_alpha5, 4, 5) * lead_cyc) % 5

    # Mixed character chi_p^{-1} (from conj(tau5) * L(E/Q(i), chi_p, 1)) at T_p = zeta_5^{-1} - 1 = -pi + O(pi^2), T_pbar = 0:
    #   T_c = -pi/2, T_a = -pi/2
    #   L_5(chi_p^{-1}) = alpha_5^(-2) * E_pbar(chi_p^{-1}) * A_chip_conjtau
    L5_chip_lead = (pow(inv_alpha5, 2, 5) * euler_pbar_mod5 * lead_chip) % 5

    # Analytic ratio L_5(chi_p^{-1}) / L_5(chi_cyc) mod pi:
    analytic_ratio_mod5 = (L5_chip_lead * pow(L5_cyc_lead, -1, 5)) % 5

    # Algebraic cubic-form prediction from det(T_c H_c + T_a H_a) = R3_cyc * T_c^3 - Q_cross * T_c * T_a^2:
    #   rho_alg = -Q_cross / R3_cyc = 2*5 + 2*5^2 + 4*5^3 + O(5^4) == 0 (mod 5)
    #   At T_c = -pi/2, T_a = -pi/2 vs T_c = +pi, T_a = 0:
    #   predicted ratio = (-1/2)^3 * (1 + rho_alg) == (-1/8) * (1 + 0) == 3 (mod 5)!
    rho_alg_mod5 = 0
    alg_pred_ratio_mod5 = ((-pow(8, -1, 5)) * (1 + rho_alg_mod5)) % 5

    assert v_E == 2 and v_Ed == 1 and v_cyc == 3 and v_chip == 3
    assert analytic_ratio_mod5 == alg_pred_ratio_mod5 == 3

    summary = {
        "field": "Q(i)",
        "prime": 5,
        "S_E": {"coeffs": S_E, "pi_expansion": b_E, "v_pi": v_E, "lead_mod_pi": lead_E},
        "S_Ed": {"coeffs": S_Ed, "pi_expansion": b_Ed, "v_pi": v_Ed, "lead_mod_pi": lead_Ed},
        "S_E_times_S_Ed": {"coeffs": prod_cyc, "pi_expansion": b_cyc, "v_pi": v_cyc, "lead_mod_pi": lead_cyc},
        "A_chip_conjtau": {"coeffs": A_chip, "pi_expansion": b_chip, "v_pi": v_chip, "lead_mod_pi": lead_chip},
        "alpha5_mod5": alpha5_mod5,
        "euler_pbar_mod5": euler_pbar_mod5,
        "L5_cyc_lead_mod5": L5_cyc_lead,
        "L5_chip_lead_mod5": L5_chip_lead,
        "analytic_ratio_mod5": analytic_ratio_mod5,
        "rho_alg_mod5": rho_alg_mod5,
        "alg_predicted_ratio_mod5": alg_pred_ratio_mod5,
        "EXACT_MOD5_MATCH": analytic_ratio_mod5 == alg_pred_ratio_mod5,
    }
    print(json.dumps(summary, indent=2))
    out_path = OUT_DIR / "frontier1c_cubic_ratio_verify.json"
    raw = (json.dumps(summary, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"Saved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()})")


if __name__ == "__main__":
    main()
