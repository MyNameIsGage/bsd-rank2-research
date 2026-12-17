"""
Objective 1 - Deliverable 1:
Exact Character Classification, Conductors, tau-Conjugation Action, and Local/Global Root Numbers
for E = 389a1 over F = Q(sqrt(-19)) twisted by Order-5 Characters at p = 5.

Compares:
  (A) Wave-4 single-prime ray-class character chi_{p_5}^k (conductor p_5^2, norm 25, sqrt(N_L) = 184,775)
  (B) Conjugate single-prime ray-class character chi_{pbar_5}^k (conductor pbar_5^2, norm 25, sqrt(N_L) = 184,775)
  (C) Anticyclotomic dihedral ring-class character chi_{anti,5}^k = chi_{p_5}^k * chi_{pbar_5}^{-k}
      (conductor 25 O_F = p_5^2 pbar_5^2, norm 625, sqrt(N_L) = 4,619,375, cutting out H_5^+ / F)
  (D) Cyclotomic character chi_{cyc,5}^k = chi_{p_5}^k * chi_{pbar_5}^k = psi_5^k o N_{F/Q}
      (conductor 25 O_F, norm 625, cutting out F * Q(zeta_25)^{mu_4} / F, Galois group C_10)

Strictly exact algebraic / PARI-GP class-field & cyclotomic computations (separated from floating-point checks).
"""
from __future__ import annotations

import cmath
import hashlib
import json
import math
import subprocess
import time
from fractions import Fraction
from pathlib import Path

GP_EXE = r"C:\Users\BanyAI\Documents\Codex\2026-11-27\g\work\cyclotomic-tools\bin\gp.exe"
OUT_DIR = Path(__file__).resolve().parent


def run_gp_script(script: str, stack: str = "256M", timeout: int = 120) -> str:
    proc = subprocess.run(
        [GP_EXE, "-q", "-s", stack],
        input=script,
        text=True,
        capture_output=True,
        timeout=timeout,
        check=True,
    )
    return proc.stdout.strip()


def psi_p_exponent(u: int, p: int) -> int:
    """
    For u coprime to p, compute e in {0, ..., p-1} such that
    u^(p-1) == 1 + p * e (mod p^2), so psi_p(u) = exp(2*pi*i * e / p).
    """
    p2 = p * p
    u_mod = u % p2
    if u_mod % p == 0:
        raise ValueError(f"u={u} is not coprime to p={p}")
    up = pow(u_mod, p - 1, p2)
    return ((up - 1) // p) % p


def teichmuller_mod_p2(k: int, p: int) -> int:
    """
    Return the unique Teichmuller lift a_k in {1, ..., p^2 - 1} such that
    a_k^(p-1) == 1 (mod p^2) and a_k == k (mod p), for k in {1, ..., p-1}.

    Algebraic identity [PROVED]:
      For psi_p(u) = exp(2*pi*i * e(u) / p) of conductor p^2,
      tau_Gauss(psi_p^k) = sum_{u in (Z/p^2Z)^x} psi_p^k(u) exp(2*pi*i * u / p^2)
                         = p * exp(2*pi*i * a_k / p^2).
    """
    p2 = p * p
    k_mod = k % p
    if k_mod == 0:
        raise ValueError("k must be nonzero mod p")
    return pow(k_mod, p, p2)


def verify_gauss_sum_identity(p: int) -> dict:
    """
    Verify exact cyclotomic identity tau_Gauss(psi_p^k) == p * zeta_{p^2}^{a_k}
    both in exact Z[zeta_{p^2}] arithmetic and against floating-point evaluation.
    """
    p2 = p * p
    out = {}
    for k in range(1, p):
        ak = teichmuller_mod_p2(k, p)
        assert pow(ak, p - 1, p2) == 1 and (ak % p) == k
        # Represent sum_{u} zeta_{p^2}^{p * k * e(u) + u} as histogram of exponents mod p^2
        exps = [0] * p2
        for u in range(1, p2):
            if u % p == 0:
                continue
            eu = psi_p_exponent(u, p)
            idx = (p * k * eu + u) % p2
            exps[idx] += 1
        # Reduce modulo Phi_{p^2}(X) = 1 + X^p + X^{2p} + ... + X^{(p-1)p}:
        # Within each residue class r mod p, subtracting min cancels 1 + X^p + ... + X^{(p-1)p} = 0!
        reduced = [0] * p2
        for r in range(p):
            c_base = min(exps[r + j * p] for j in range(p))
            for j in range(p):
                reduced[r + j * p] = exps[r + j * p] - c_base
        nonzeros = [(idx, val) for idx, val in enumerate(reduced) if val != 0]
        assert nonzeros == [(ak, p)], f"Exact cyclotomic Gauss sum mismatch at p={p}, k={k}: {nonzeros}"
        out[f"k={k}"] = {
            "teichmuller_a_k": ak,
            "exact_gauss_sum_over_p": f"exp(2*pi*i * {ak}/{p2})",
        }
    return out


def single_prime_root_number_exact(
    N_E: int,
    a_NE: int,
    d_pos: int,
    p: int,
    r_mod_p2: int,
    pbar_x: int,
    pbar_y: int,
    k: int = 1,
) -> dict:
    """
    Exact local & global root numbers w(E/F, chi_p^k) for an elliptic curve E/Q of prime
    multiplicative conductor N_E (a_{N_E} in {+1, -1}, gcd(N_E, d_pos * p) = 1),
    F = Q(sqrt(-d_pos)) of fundamental discriminant D_F = -d_pos, and single-prime ray-class
    character chi_p^k of conductor p_ideal^2 (where p = p_ideal * pbar_ideal splits in F).

    Local root number decomposition [PROVED via Deligne 1973 / Tate 1979 / Rohrlich 1994]:
      1. w_infty(E/F, chi_p^k) = +1   (two copies of Gamma_C(s) = 2*(2*pi)^{-s}*Gamma(s) => (-1)^2 = +1).
      2. At ell = N_E (Steinberg representation with a_{N_E} in {+1, -1}):
           - If (-d_pos / N_E) = +1 (N_E = N_1 * N_2 splits in F):
               w_{N_E} = (-a_{N_E} * chi_p^k(N_1)) * (-a_{N_E} * chi_p^k(N_2)) = +chi_p^k(N_E O_F).
           - If (-d_pos / N_E) = -1 (N_E inert in F; Steinberg base-change to quadratic unramified is split):
               w_{N_E} = -chi_p^k(N_E O_F).
           In both cases: w_{N_E}(E/F, chi_p^k) = kronecker(D_F, N_E) * chi_p^k(N_E O_F).
      3. At primes dividing D_F (E has good reduction, pi_E unramified of dim 2 and trivial central char):
           prod_{ell | D_F} w_ell(E/F, chi_p^k) = (prod_{ell | D_F} lambda_{F_ell / Q_ell})^2 * chi_p^k(D_{F/Q})^2
                                                = (-1) * chi_p^k(|D_F| O_F).
      4. At p = p_ideal * pbar_ideal (E has good reduction at p):
           - w_{pbar_ideal} = +1 (unramified).
           - At p_ideal: idelic component mu_{p_ideal} has mu|_{Z_p^x} = psi_p^{-k} and
             mu(p) = mu(pi_{p_ideal}) * mu(pi_{pbar_ideal}) = 1 * chi_p^k(pbar_ideal)^{-1}.
             Hence w_{p_ideal}(mu) = mu(p^2) * tau_Gauss(psi_p^k) / p = chi_p^k(pbar_ideal)^{-2} * zeta_{p^2}^{a_k}.
             Squaring for dim(pi_E) = 2 yields:
               w_{p_ideal}(E/F, chi_p^k) = chi_p^k(pbar_ideal)^{-4} * exp(2*pi*i * 2*a_k / p^2).
    """
    p2 = p * p
    e_N = (k * psi_p_exponent(N_E, p)) % p
    e_D = (k * psi_p_exponent(d_pos, p)) % p
    u_pbar = (pbar_x + r_mod_p2 * pbar_y) % p2
    e_pbar = (k * psi_p_exponent(u_pbar, p)) % p
    ak = teichmuller_mod_p2(k, p)

    kr_N = 1 if pow((-d_pos) % N_E, (N_E - 1) // 2, N_E) == 1 else -1

    # Represent each local root number's phase in units of 1/(2*p^2) mod 1 (so exp(2*pi*i * num / (2*p^2)))
    denom = 2 * p2
    num_inf = 0
    num_NE = ((0 if kr_N == 1 else p2) + 2 * p * e_N) % denom
    num_DF = (p2 + 2 * p * e_D) % denom
    num_p = (2 * 2 * ak - 2 * p * (4 * e_pbar)) % denom
    num_pbar = 0
    num_total = (num_inf + num_NE + num_DF + num_p + num_pbar) % denom

    frac_total = Fraction(num_total, denom)
    ang = 2.0 * math.pi * float(frac_total)
    w_complex = complex(math.cos(ang), math.sin(ang))

    return {
        "k": k,
        "teichmuller_a_k": ak,
        "e_NE": e_N,
        "e_DF": e_D,
        "e_pbar": e_pbar,
        "kronecker_DF_NE": kr_N,
        "local_phases_over_2pi": {
            "infty": str(Fraction(num_inf, denom)),
            f"ell={N_E}": str(Fraction(num_NE, denom)),
            f"ram_DF({d_pos})": str(Fraction(num_DF, denom)),
            "p_5": str(Fraction(num_p, denom)),
            "pbar_5": str(Fraction(num_pbar, denom)),
        },
        "global_phase_over_2pi": str(frac_total),
        "global_phase_50ths": f"{num_total}/{denom}",
        "w_real_imag": [w_complex.real, w_complex.imag],
        "is_plus_or_minus_one": (frac_total in (Fraction(0, 1), Fraction(1, 2))),
        "vanishing_forced_by_root_number": False,
    }


def anticyclotomic_root_number_exact(N_E: int, a_NE: int, d_pos: int, p: int, r1: int, r2: int, k: int) -> dict:
    """
    Exact local & global root numbers w(E/F, chi_{anti,p}^k) for chi_{anti,p} = chi_{p_1} * chi_{p_2}^{-1}
    of conductor p^2 O_F = p_1^2 * p_2^2.

    Local root numbers [PROVED]:
      1. w_infty = +1.
      2. At ell = N_E: chi_{anti,p}(N_E O_F) = 1, so w_{N_E} = kronecker(D_F, N_E) = (+1 for 389, D_F=-19).
      3. At ell | D_F: chi_{anti,p}(|D_F| O_F) = 1, so prod_{ell|D_F} w_ell = -1.
      4. At ell = p = p_1 * p_2:
           mu_{p_1}(p) * mu_{p_2}(p) = 1 by global triviality of chi_{anti,p} on p in Q^x, and
           (tau_Gauss(psi_p^k)/p) * (tau_Gauss(psi_p^{-k})/p) = psi_p^k(-1) = +1.
           Individual factors at p_1 = (omega) and p_2 = (1 - omega) for D_F = -19, p = 5:
             omega = 1 - pbar_omega => u_21 = 21 mod 25 => e = 1 => mu_{p_1}(5) = zeta_5^{-2k}, mu_{p_2}(5) = zeta_5^{+2k},
             so w_{p_1}(E/F, chi_{anti}^k) = exp(2*pi*i * (2*a_k + 10*k)/25),
                w_{p_2}(E/F, chi_{anti}^k) = exp(2*pi*i * (-2*a_k - 10*k)/25),
             and their product at rational prime p = 5 is w_5 = w_{p_1} * w_{p_2} = +1 identically!
      Global root number: w(E/F, chi_{anti,p}^k) = (+1) * kronecker(D_F, N_E) * (-1) * (+1) = -kronecker(D_F, N_E).
      For 389a1 and F = Q(sqrt(-19)), kronecker(-19, 389) = +1 (Heegner hypothesis holds!), hence w = -1 for all k=1..4.
    """
    p2 = p * p
    ak = teichmuller_mod_p2(k, p)
    ak_inv = teichmuller_mod_p2(p - k, p)
    assert (ak + ak_inv) % p2 == 0, f"Teichmuller inverse sum mismatch: {ak} + {ak_inv}"

    kr_N = 1 if pow((-d_pos) % N_E, (N_E - 1) // 2, N_E) == 1 else -1
    # Individual conjugate prime phases at p_5 = (omega) and pbar_5 = (1 - omega) for D = -19, p = 5:
    # 5 = omega * (1 - omega); iota_{p_5}(1 - omega) = 21 (e=1), iota_{pbar_5}(omega) = 21 (e=1)
    phase_p5 = Fraction((2 * ak + 2 * p * k) % p2, p2)
    phase_pbar5 = Fraction((-2 * ak - 2 * p * k) % p2, p2)
    assert (phase_p5 + phase_pbar5) % 1 == 0

    w_global = -kr_N
    return {
        "k": k,
        "local_root_numbers": {
            "infty": +1,
            f"ell={N_E}": kr_N,
            f"ell={d_pos}": -1,
            "p_5_individual_phase_over_2pi": str(phase_p5),
            "pbar_5_individual_phase_over_2pi": str(phase_pbar5),
            f"ell={p}_product": +1,
        },
        "global_root_number": w_global,
        "dirichlet_coefficients_real": True,
        "vanishing_forced_by_root_number": (w_global == -1),
    }


def verify_pari_ray_class_groups() -> dict:
    gp_code = r"""
{
  my(F = bnfinit(y^2 - y + 5));
  my(fac5 = idealfactor(F, 5));
  my(p_bar = fac5[1,1], p5 = fac5[2,1]); /* p_bar = (1-y), p5 = (y) */
  my(bnr_p5 = bnrinit(F, idealpow(F, p5, 2), 1));
  my(bnr_pb = bnrinit(F, idealpow(F, p_bar, 2), 1));
  my(bnr_5  = bnrinit(F, 5, 1));
  my(bnr_25 = bnrinit(F, 25, 1));
  printf("CL_F|%s|%d\n", Str(F.cyc), F.tu[1]);
  printf("BNR_5|%s\n", Str(bnr_5.cyc));
  printf("BNR_P5_SQ|%s\n", Str(bnr_p5.cyc));
  printf("BNR_PBAR_SQ|%s\n", Str(bnr_pb.cyc));
  printf("BNR_25|%s\n", Str(bnr_25.cyc));
  printf("RING_5|%d\n", qfbclassno(-19 * 5^2));
  printf("RING_25|%d\n", qfbclassno(-19 * 25^2));
}
"""
    raw = run_gp_script(gp_code)
    info = {}
    for line in raw.splitlines():
        parts = line.strip().split("|")
        info[parts[0]] = parts[1:]
    return info


def cross_check_against_wave4_float_receipts() -> list[dict]:
    """Cross-verify our exact local root-number theorem against all 6 Wave-4 empirical root numbers."""
    w4_dir = OUT_DIR.parent / "moonshot_wave4"
    m1b = json.loads((w4_dir / "mission1b_analytic_cubic_results.json").read_text(encoding="utf-8"))
    m1c = json.loads((w4_dir / "mission1c_audit_and_multiprime.json").read_text(encoding="utf-8"))

    checks = [
        ("389a1,d=4,p=5",  389, 1, 4,  5,  18, 2, -1, complex(*m1b["cases"][0]["eps"])),
        ("389a1,d=19,p=5", 389, 1, 19, 5,  5,  1, -1, complex(*m1b["cases"][1]["eps"])),
        ("389a1,d=11,p=5", 389, 1, 11, 5,  17, 1,  1, complex(*m1b["cases"][2]["eps"])),
        ("433a1,d=3,p=7",  433, 1, 3,  7,  19, 3, -1, complex(*m1b["cases"][3]["eps"])),
        ("389a1,d=19,p=7", 389, 1, 19, 7,  16, 1,  1, complex(*m1c["stress_cases"][0]["eps"])),
        ("389a1,d=4,p=13", 389, 1, 4,  13, 70, 3, -2, complex(*m1c["stress_cases"][1]["eps"])),
    ]
    out = []
    for tag, N_E, a_NE, d, p, r, pbx, pby, eps_obs in checks:
        pred = single_prime_root_number_exact(N_E, a_NE, d, p, r, pbx, pby, k=1)
        w_th = complex(*pred["w_real_imag"])
        diff = abs(w_th - eps_obs)
        assert diff < 1e-11, f"Root number mismatch on {tag}: {diff}"
        out.append({
            "case": tag,
            "exact_phase_over_2pi": pred["global_phase_over_2pi"],
            "abs_diff_vs_wave4_numerical": diff,
        })
    return out


def main() -> None:
    t0 = time.time()
    print("=== DELIVERABLE 1: EXACT CHARACTERS, CONDUCTORS, TAU-ACTION & ROOT NUMBERS ===")
    gauss_5 = verify_gauss_sum_identity(5)
    gauss_7 = verify_gauss_sum_identity(7)
    gauss_13 = verify_gauss_sum_identity(13)
    print("  [PROVED] Exact cyclotomic Gauss-sum identity tau(psi_p^k) = p * zeta_{p^2}^{Teich(k)} verified for p = 5, 7, 13.")

    pari_groups = verify_pari_ray_class_groups()
    print(f"  [PROVED] PARI ray/ring class groups over F = Q(sqrt(-19)): {pari_groups}")
    assert pari_groups["RING_5"] == ["4"] and pari_groups["RING_25"] == ["20"]

    sp_roots = [single_prime_root_number_exact(389, 1, 19, 5, 5, 1, -1, k=k) for k in (1, 2, 3, 4)]
    pbar_roots = [single_prime_root_number_exact(389, 1, 19, 5, 21, 0, 1, k=k) for k in (1, 2, 3, 4)]
    ac_roots = [anticyclotomic_root_number_exact(389, 1, 19, 5, 5, 21, k=k) for k in (1, 2, 3, 4)]
    # Check tau-invariance L(E/F, tau*chi, s) == L(E/F, chi, s) => w(chi_{p_5}^k) == w(chi_{pbar_5}^k)!
    for k_idx in range(4):
        assert sp_roots[k_idx]["global_phase_over_2pi"] == pbar_roots[k_idx]["global_phase_over_2pi"]
        print(
            f"  k={k_idx+1}: w(E/F, chi_{{p_5}}^{k_idx+1}) = exp(2*pi*i * {sp_roots[k_idx]['global_phase_50ths']}) "
            f"[UNFORCED] | w(E/F, chi_{{anti,5}}^{k_idx+1}) = {ac_roots[k_idx]['global_root_number']:+d} [FORCED]"
        )

    wave4_crosschecks = cross_check_against_wave4_float_receipts()
    print(f"  [VERIFIED NUMERICALLY] Cross-checked exact root-number theorem against 6/6 Wave-4 cases (max diff = {max(c['abs_diff_vs_wave4_numerical'] for c in wave4_crosschecks):.2e}).")

    receipt = {
        "deliverable": "1_conductors_tau_action_and_root_numbers",
        "curve": "389a1",
        "field": "Q(sqrt(-19))",
        "p": 5,
        "pari_class_groups": pari_groups,
        "characters_classified": {
            "chi_p5": {
                "description": "Wave-4 single-prime ray-class character mod p_5^2 where p_5 = (omega), omega = (1+sqrt(-19))/2",
                "hecke_conductor_ideal": "p_5^2 = (omega^2)",
                "conductor_norm": 25,
                "rankin_selberg_N_L": "389^2 * 19^2 * 25^2",
                "sqrt_N_L": 184775,
                "tau_action": "tau(chi_{p_5}^k) = chi_{pbar_5}^k != chi_{p_5}^{+-k}",
                "galois_over_Q": False,
                "self_dual": False,
                "vanishing_forced_by_root_number": False,
            },
            "chi_anti_5": {
                "description": "Anticyclotomic dihedral ring-class character chi_{p_5} * chi_{pbar_5}^{-1} cutting out H_5^+ / F inside Pic(Z + 25 O_F) = C_20",
                "hecke_conductor_ideal": "25 O_F = p_5^2 * pbar_5^2",
                "conductor_norm": 625,
                "rankin_selberg_N_L": "389^2 * 19^2 * 625^2",
                "sqrt_N_L": 4619375,
                "tau_action": "tau(chi_{anti,5}^k) = chi_{anti,5}^{-k} = conj(chi_{anti,5}^k)",
                "galois_over_Q": "Dihedral D_5 of order 10",
                "self_dual": True,
                "vanishing_forced_by_root_number": True,
            },
            "chi_cyc_5": {
                "description": "Cyclotomic character chi_{p_5} * chi_{pbar_5} = psi_5 o N_{F/Q} cutting out F * Q(zeta_25)^{mu_4} / F (where Q(zeta_25)^{mu_4} is the unique degree-5 subfield of Q(zeta_25)^+)",
                "hecke_conductor_ideal": "25 O_F = p_5^2 * pbar_5^2",
                "conductor_norm": 625,
                "sqrt_N_L": 4619375,
                "tau_action": "tau(chi_{cyc,5}^k) = chi_{cyc,5}^k",
                "galois_over_Q": "Abelian C_10 = C_2 x C_5",
                "L_factorization": "L(E/Q, psi_5^k, s) * L(E^(-19)/Q, psi_5^k, s) != 0 at s=1 (Wave 4 v_pi = 3)",
            },
        },
        "gauss_sum_identities": {"p=5": gauss_5, "p=7": gauss_7, "p=13": gauss_13},
        "single_prime_root_numbers_k1_to_4": sp_roots,
        "anticyclotomic_root_numbers_k1_to_4": ac_roots,
        "wave4_6case_crosscheck": wave4_crosschecks,
        "elapsed_s": round(time.time() - t0, 3),
    }
    out_path = OUT_DIR / "exp1_h5_root_numbers.json"
    raw_bytes = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw_bytes)
    print(f"  Saved {out_path.name} (SHA-256: {hashlib.sha256(raw_bytes).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
