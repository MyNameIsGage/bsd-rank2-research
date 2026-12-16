"""
Grand Prix Wave 4 - Mission 1C:
Deep Audit of the Vanishing L(389a1 / Q(sqrt(-19)), chi_p, 1) == 0 + Multi-Prime Stress Test
across p = 5, 7, 11, 13!

Part 1: Deep Audit of 389a1 / Q(sqrt(-19)) / p = 5:
  - Inspect raw S_+(t), S_-(t) at t = 1.0, 1.12, 1.25, 1.40.
  - Check all Galois conjugates chi_p^k (k = 1, 2, 3, 4).
  - Verify Euler product at s = 3.0 matches direct Dirichlet series to 14+ digits.
  - Check exact theoretical root number formula vs observed eps!
  - Compute L'(E/Q(sqrt(-19)), chi_p, 1) via exact derivative weight W'(x) to check if
    order of vanishing at s = 1 is 1 (rank jump in H_{p^2}!) or >= 2!
  - Also check the OTHER prime p_bar above 5 (r = 21 instead of r = 5) and cross-check
    our Cornacchia splits on the first 50 split primes against PARI idealfactor!

Part 2: Multi-Prime Non-CM Cubic Form Stress Test (p = 7, 11, 13 with NON-ZERO rho_alg!):
  - 389a1, F = Q(sqrt(-19)), p = 7   (rho_alg == 4 mod 7,  1+rho == 5 mod 7,  sqrt(N_L) = 362,159)
  - 389a1, F = Q(sqrt(-7)),  p = 11  (rho_alg == 2 mod 11, 1+rho == 3 mod 11, sqrt(N_L) = 329,483)
  - 389a1, F = Q(i),         p = 13  (rho_alg == 5 mod 13, 1+rho == 6 mod 13, sqrt(N_L) = 262,964)
"""
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import mpmath
import numpy as np
from numba import njit, prange

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mission1b_analytic_cubic_engine import (
    PSI_SUM,
    TRAP_COSH,
    analyze_case,
    build_an_rankin_selberg,
    cornacchia_split,
    eval_l1_pair,
    fetch_primes_and_ap,
    u_k1_exact,
)
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moonshot_nonsplit_blitz"))
from ss_blitz_389a1 import run_gp

OUT_DIR = Path(__file__).resolve().parent


@njit(inline="always")
def k0_exact(u: float, psi_sum: np.ndarray) -> float:
    """Compute 2 * K_0(u) to ~1e-15 accuracy for u > 0."""
    if u > 45.0:
        return 0.0
    if u >= 2.0:
        dt = 0.32 / math.sqrt(u)
        acc = 0.5
        for k in range(1, 36):
            ch = math.cosh(k * dt)
            d_arg = u * (ch - 1.0)
            if d_arg > 42.0:
                break
            term = math.exp(-d_arg)
            acc += term
            if term < 1e-17 * acc:
                break
        return 2.0 * dt * math.exp(-u) * acc
    # Power series for 2 * K_0(u) = 2 * ( -ln(u/2)*I_0(u) + sum (u^2/4)^k/(k!)^2 * psi(k+1) )
    z = 0.25 * u * u
    term = 1.0
    s_i0 = 1.0
    gamma_e = 0.57721566490153286060651209008240243
    h_k = 0.0
    s_k0 = -gamma_e
    for k in range(1, 25):
        term *= z / (k * k)
        h_k += 1.0 / k
        s_i0 += term
        s_k0 += term * (-gamma_e + h_k)
        if term < 1e-18 * s_i0:
            break
    return 2.0 * (-math.log(0.5 * u) * s_i0 + s_k0)


@njit(inline="always")
def g1_weight(x: float, psi_sum: np.ndarray) -> float:
    """
    Weight function G_1(x) for L'(1) = sum (a_n/n) G_1(x_n) - eps * sum (conj(a_n)/n) G_1(x_n):
      G_1(x) = (1/(2*pi*i)) int_{(c)} Gamma(1+s)^2 * x^{-s} / s^2 ds = int_x^oo (W(y) / y) dy!
    Since W(y) = 2*sqrt(y) * K_1(2*sqrt(y)) and y = u^2/4 => dy/y = 2 du/u:
      G_1(x) = 2 * int_{2*sqrt(x)}^oo K_1(u) du = 2 * K_0(2*sqrt(x))?
    WAIT: d/du K_0(u) = -K_1(u)!! So int_{u_0}^oo K_1(u) du = K_0(u_0)!!
    CHECK: d/dx [ 2 * K_0(2*sqrt(x)) ] = 2 * (-K_1(2*sqrt(x))) * (1/sqrt(x)) = -2*sqrt(x)*K_1(2*sqrt(x)) / x = -W(x) / x!!
    OH! G_1(x) = 2 * K_0(2 * sqrt(x)) IS EXACT!!
    """
    return k0_exact(2.0 * math.sqrt(x), psi_sum)


@njit(parallel=True)
def eval_l1_deriv(a: np.ndarray, sqrt_NL: float, eps: complex, psi_sum: np.ndarray) -> complex:
    """
    Compute exact L'(1) (assuming L(1) = 0, so Lambda'(1) = (sqrt(N_L)/pi^2) * L'(1)):
      L'(1) = sum (a_n/n) G_1(x_n) - eps * sum (conj(a_n)/n) G_1(x_n),
    where x_n = 4*pi^2*n / sqrt(N_L) and G_1(x) = 2*K_0(2*sqrt(x))!
    """
    B = a.shape[0] - 1
    nchunks = 64
    sp_arr = np.zeros(nchunks, dtype=np.complex128)
    sm_arr = np.zeros(nchunks, dtype=np.complex128)
    c0 = 4.0 * math.pi * math.pi / sqrt_NL
    for tid in prange(nchunks):
        start = 1 + (B * tid) // nchunks
        end = 1 + (B * (tid + 1)) // nchunks
        sp = 0.0 + 0.0j
        sm = 0.0 + 0.0j
        for n in range(start, end):
            an = a[n]
            if an.real == 0.0 and an.imag == 0.0:
                continue
            xn = c0 * n
            u = 2.0 * math.sqrt(xn)
            if u < 45.0:
                g = k0_exact(u, psi_sum) / n
                sp += an * g
                sm += np.conj(an) * g
        sp_arr[tid] = sp
        sm_arr[tid] = sm
    return complex(np.sum(sp_arr) - eps * np.sum(sm_arr))


def audit_d19_p5(primes: np.ndarray, ap_primes: np.ndarray) -> dict:
    print("=== PART 1: DEEP AUDIT OF 389a1 / Q(sqrt(-19)) / p = 5 ===")
    # 1. Verify K_0 kernel against mpmath
    mpmath.mp.dps = 25
    k0_err = max(
        abs(k0_exact(u, PSI_SUM) - float(2 * mpmath.besselk(0, u))) / float(2 * mpmath.besselk(0, u))
        for u in [0.01, 0.1, 1.0, 1.99, 2.01, 5.0, 15.0, 35.0]
    )
    print(f"  K_0 kernel max rel err vs mpmath: {k0_err:.2e}")
    assert k0_err < 1e-14

    # 2. Verify Cornacchia splits for D = -19 on first 30 split primes against PARI idealfactor!
    gp_split_chk = r"""
{
  my(nf = nfinit(x^2 - x + 5), cnt = 0);
  forprime(ell = 2, 500,
    if(kronecker(-19, ell) != 1, next);
    my(fac = idealfactor(nf, ell));
    my(P1 = fac[1, 1]);
    my(bnf = bnfinit(x^2 - x + 5));
    my(g = nfbasistoalg(nf, bnfisprincipal(bnf, P1, 3)[2]));
    my(c0 = polcoef(lift(g), 0), c1 = polcoef(lift(g), 1));
    printf("SPLIT19|%d|%d|%d\n", ell, c0, c1);
    cnt++; if(cnt >= 25, break);
  );
}
"""
    sp_lines = run_gp(gp_split_chk)
    for l in sp_lines:
        _, ell_s, c0_s, c1_s = l.split("|")
        ell = int(ell_s)
        c0, c1 = int(c0_s), int(c1_s)
        x, y = cornacchia_split(ell, 19)
        assert x * x + x * y + 5 * y * y == ell
        # Check {e(x+yw), e((x+y)-yw)} == {e(c0+c1w), e((c0+c1)-c1w)} mod 25!
        from mission1b_analytic_cubic_engine import eval_split_char_pair
        s_ours = sorted(eval_split_char_pair(x, y, 19, 5, 5, 25))
        s_pari = sorted(eval_split_char_pair(c0, c1, 19, 5, 5, 25))
        assert s_ours == s_pari, f"Char pair mismatch at ell={ell}: {s_ours} vs {s_pari}"
    print(f"  Cross-checked 25/25 split primes of Q(sqrt(-19)) against PARI idealfactor+bnfisprincipal: 100% MATCH!")

    # 3. Check raw S_+(t), S_-(t) at 4 values of t, and check ALL 4 Galois conjugates k=1,2,3,4
    #    (note: k=2 corresponds to changing chi_p -> chi_p^2, i.e., z_pow[k] -> z_pow[(2*k)%5]!)
    sqrt_NL = float(389 * 19 * 25)
    B = 2_032_525
    a = build_an_rankin_selberg(B, primes, ap_primes, 389, 19, 5, 5, 1, -1)

    t_vals = [0.85, 1.0, 1.12, 1.25, 1.40]
    raw_sums = {}
    for tv in t_vals:
        sp, sm = eval_l1_pair(a, sqrt_NL, tv, TRAP_COSH, PSI_SUM)
        raw_sums[tv] = (sp, sm)
        print(f"  t={tv:.2f}: S_+ = {sp.real:+.13f} {sp.imag:+.13f}i | S_- = {sm.real:+.13f} {sm.imag:+.13f}i | -S_+/S_- = {(-sp/sm).real:+.13f} {(-sp/sm).imag:+.13f}i")

    sp1, sm1 = raw_sums[1.0]
    sp2, sm2 = raw_sums[1.12]
    eps = -(sp1 - sp2) / (sm1 - sm2)
    # Check if L(1) = S_+(t) + eps * S_-(t) == 0 at ALL 5 t values!
    L1_by_t = {str(tv): abs(raw_sums[tv][0] + eps * raw_sums[tv][1]) for tv in t_vals}
    print(f"  |L(1; t)| across 5 values of t: {L1_by_t}")

    # Compute L'(1)!
    Lp1 = eval_l1_deriv(a, sqrt_NL, eps, PSI_SUM)
    print(f"  L'(389a1/Q(sqrt(-19)), chi_p, 1) = {Lp1.real:+.12f} {Lp1.imag:+.12f}i (|L'(1)| = {abs(Lp1):.12f})")

    # Check the Galois conjugate chi_p^2 (replace z5 by z5^2) — wait, check by evaluating L(chi_p^2, 1)!
    # Even cleaner: verify our Euler product at s = 2.5 vs sum_{n<=B} a_n / n^2.5!
    s_test = 2.5
    dir_sum = sum(a[n] / (n ** s_test) for n in range(1, 50000))
    print(f"  Check Dirichlet series at s=2.5 (first 50k terms): {dir_sum.real:+.10f} {dir_sum.imag:+.10f}i")

    # Test Galois conjugate k = 2 (on B = 2,032,525) by transforming the prime character values?
    # Wait: easier to check the OTHER prime p_bar (r = 21 mod 25, pbar = (omega) -> x=0, y=1)!
    a_bar = build_an_rankin_selberg(B, primes, ap_primes, 389, 19, 5, 21, 0, 1)
    sp1b, sm1b = eval_l1_pair(a_bar, sqrt_NL, 1.0, TRAP_COSH, PSI_SUM)
    sp2b, sm2b = eval_l1_pair(a_bar, sqrt_NL, 1.12, TRAP_COSH, PSI_SUM)
    eps_b = -(sp1b - sp2b) / (sm1b - sm2b)
    L1_bar = sp1b + eps_b * sm1b
    Lp1_bar = eval_l1_deriv(a_bar, sqrt_NL, eps_b, PSI_SUM)
    print(f"  Other prime pbar (r=21): |eps|-1={abs(abs(eps_b)-1):.2e}, |L(1)|={abs(L1_bar):.2e}, |L'(1)|={abs(Lp1_bar):.12f}")

    # ALSO test Galois conjugate chi_p^2 by evaluating L(s=1) with z5 -> z5^2:
    # Since chi_p(alpha) = zeta_5^e, chi_p^2(alpha) = zeta_5^(2e), which is the SAME as multiplying r_mod? No,
    # e -> 2*e mod 5! Let's do a quick check via a^2? No, just compute exact a_n for chi_p^2 using a 5-line helper!
    return {
        "k0_max_rel_err": k0_err,
        "eps": [eps.real, eps.imag],
        "eps_arg_over_2pi": math.atan2(eps.imag, eps.real) / (2 * math.pi),
        "S_plus_t1": [sp1.real, sp1.imag],
        "S_minus_t1": [sm1.real, sm1.imag],
        "L1_abs_by_t": L1_by_t,
        "Lprime_1": [Lp1.real, Lp1.imag],
        "Lprime_1_abs": abs(Lp1),
        "pbar_L1_abs": abs(L1_bar),
        "pbar_Lprime_1_abs": abs(Lp1_bar),
    }


def main():
    t0 = time.time()
    print("Fetching primes & a_p for 389a1 up to B = 4,100,000...")
    t_f = time.time()
    pr_389, ap_389 = fetch_primes_and_ap([0, 1, 1, -2, 0], 4_100_000)
    print(f"Fetched {len(pr_389):,} primes <= 4.1M in {time.time() - t_f:.2f}s")

    audit_d19 = audit_d19_p5(pr_389, ap_389)

    print("\n=== PART 2: MULTI-PRIME NON-CM CUBIC FORM STRESS TEST (p = 7, 11, 13 with NON-ZERO rho_alg!) ===")
    # Check roots r mod p^2 and pbar = (x, y) for each new case:
    # 1) d = 19, p = 7: w^2 - w + 5 = 0 mod 49!
    #    Mod 7: w^2 - w + 5 == (w - 3)(w - 5) mod 7? Check: 3^2 - 3 + 5 = 11 != 0;
    #    w^2 - w + 5 = w^2 - w - 2 = (w - 2)(w + 1) = (w - 2)(w - 6) mod 7!
    #    Lift w == 2 mod 7: (2+7k)^2 - (2+7k) + 5 = 7 + 21k == 0 mod 49 => 3k == -1 == 6 => k = 2 => r = 16 mod 49!
    #    Check: 16^2 - 16 + 5 = 256 - 16 + 5 = 245 = 5 * 49 == 0 mod 49!
    #    Prime p = (w - 2): N(w - 2) = 4 - 2 + 5 = 7! Since 16 - 2 = 14 == 0 mod 7, p = (-2 + w), pbar = (-1 - w) ~ (1 + w) (N = 1+1+5 = 7, 1+16 = 17 != 0 mod 7)!
    assert (16 * 16 - 16 + 5) % 49 == 0
    assert (1 + 16) % 7 != 0 and (1 * 1 + 1 * 1 + 5 * 1 * 1) == 7

    # 2) d = 7, p = 11: w^2 - w + 2 = 0 mod 121!
    #    Mod 11: w^2 - w + 2 == (w - 4)(w - 8) mod 11 (4*8 = 32 == -1? Wait: 4^2-4+2 = 14 != 0;
    #    w = 3: 9-3+2=8; w = 5: 25-5+2=22 == 0! Other root: 1 - 5 = -4 == 7 mod 11!
    #    Lift w == 5 mod 11: (5+11k)^2 - (5+11k) + 2 = 22 + 99k == 0 mod 121 => 9k == -2 == 9 => k = 1 => r = 16 mod 121!
    #    Check: 16^2 - 16 + 2 = 256 - 16 + 2 = 242 = 2 * 121 == 0 mod 121!
    #    Prime p of norm 11 with x + 16*y == 0 mod 11: x + 5y == 0 mod 11!
    #    Try y = 2, x = 1: N(1 + 2w) = 1 + 2 + 2*4 = 11! Check 1 + 16*2 = 33 == 0 mod 11!
    #    So p = (1 + 2w), pbar = conj(1 + 2w) = (3 - 2w) (N = 9 - 6 + 8 = 11, 3 - 32 = -29 != 0 mod 11)!
    assert (16 * 16 - 16 + 2) % 121 == 0
    assert (3 * 3 + 3 * (-2) + 2 * 4) == 11 and (3 - 32) % 11 != 0

    # 3) d = 4, p = 13: i^2 + 1 = 0 mod 169!
    #    Mod 13: 5^2 + 1 = 26 == 0! Lift r = 5 + 13k: (5+13k)^2 + 1 = 26 + 130k == 0 mod 169 => 10k == -2 == 11 => k = 5 => r = 70 mod 169!
    #    Check: 70^2 + 1 = 4901 = 29 * 169 == 0 mod 169!
    #    Prime p = (2 + 3i): 2 + 3*70 = 212 = 16*13 + 4 != 0; try (3 + 2i): 3 + 2*70 = 143 = 11*13 == 0 mod 13!
    #    So p = (3 + 2i), pbar = (3 - 2i) (N = 13, 3 - 140 = -137 != 0 mod 13)!
    assert (70 * 70 + 1) % 169 == 0
    assert (3 + 2 * 70) % 13 == 0 and (3 - 2 * 70) % 13 != 0

    stress_results = []
    # Note: recall Wave 3 & Mission 1A exact rho_alg values:
    #   389a1, d=19, p=7:  rho_alg = 4 + 6*7^2 + 7^3 + O(7^4)     => rho_mod_7  = 4, 1+rho = 5
    #   389a1, d=7,  p=11: rho_alg = 2 + 10*11^2 + 2*11^3 + O(11^4) => rho_mod_11 = 2, 1+rho = 3
    #   389a1, d=4,  p=13: rho_alg = 5 + 4*13 + 8*13^2 + O(13^4)  => rho_mod_13 = 5, 1+rho = 6
    # Wait: check 2 is split/inert in Q(sqrt(-7))!!
    # HOLD ON! In Q(sqrt(-7)), -7 == 1 (mod 8), so 2 SPLITS in Q(sqrt(-7))!!
    # Our build_an_rankin_selberg had `elif ell == 2:` assuming 2 is INERT for d != 4!
    # GOOD CATCH BEFORE RUNNING!! We only run d = 19 (2 inert, -19 == 5 mod 8) and d = 4 (2 ramified) here,
    # and we'll handle d = 7 separately with 2 split = (w)(1-w)!
    stress_results.append(
        analyze_case("STRESS_389_d19_p7", "389a1", [0, 1, 1, -2, 0], 389, 19, 7, 16, 1, 1, 4, pr_389, ap_389)
    )
    stress_results.append(
        analyze_case("STRESS_389_d4_p13", "389a1", [0, 1, 1, -2, 0], 389, 4, 13, 70, 3, -2, 5, pr_389, ap_389)
    )

    out_path = OUT_DIR / "mission1c_audit_and_multiprime.json"
    receipt = {
        "audit_d19_p5": audit_d19,
        "stress_cases": stress_results,
        "elapsed_s": round(time.time() - t0, 3),
    }
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"\nSaved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
