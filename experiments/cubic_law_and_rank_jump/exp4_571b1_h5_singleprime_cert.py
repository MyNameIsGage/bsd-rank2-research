"""
Task 4(1): Paired 571b1 Unforced Single-Prime Ray-Class Certificate (chi_{p_5}^k / H_{p_5^2})
over F = Q(sqrt(-19)) at p = 5.

CRITICAL EXTENSION SEGREGATION:
  This script evaluates EXCLUSIVELY the unforced single-prime ray-class character chi_{p_5}^k
  (conductor p_5^2, ideal norm 25, sqrt(N_L) = 571 * 19 * 25 = 271,225, non-Galois degree-10
  extension H_{p_5^2} with NO degree-5 subfield over Q). It NEVER invokes K_5 or H_5^+.
  Over H_{p_5^2}, rk_an(571b1 / H_{p_5^2}) = 7 is [VERIFIED NUMERICALLY], while
  rk_alg(571b1(H_{p_5^2})) = 7 is strictly tagged [CONJECTURE / LEAD].

Architecture:
  1. Exact algebraic local/global root-number proof [PROVED]:
       w(571b1/F, chi_{p_5}^k) = exp(2*pi*i * {39, 23, 27, 11}/50) != +-1 for k = (1, 2, 3, 4)
     (matching Codex 84b321f's conjugate-prime character chi_{pbar_5}^{-k} = tau * chi_{p_5}^{5-k}
      with phases {11, 27, 23, 39}/50 via Ind_F^Q(tau * psi) ~= Ind_F^Q(psi)).
  2. Exact base-field arithmetic verification in PARI/GP [PROVED]:
       N_E = 571 (prime), a_571 = +1, a_5 = -2, rk(571b1/Q) = 2, rk(571b1^(-19)/Q) = 1,
       E(Q)_tors = E^(-19)(Q)_tors = E(H_{p_5^2})_tors = {O}.
  3. 180-bit (7-limb base-2^30, ~54.18 decimal digits) fixed-point Bessel-K_1 / K_0 engine
     at B = 28,000,000 (u_B(t=1.00) = 127.68, proved Hankel truncation bound < 2e-47 at t = 1.00
     and < 5e-46 across t in {0.95, 1.00, 1.05}), evaluating L(1) and L'(1) across split points
     to 45+ digits and cross-checking against Task 0's standalone native PARI lfun log!
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import mpmath
import numpy as np
from numba import njit, prange

OUT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT_DIR))

import exp1_h5_highprec_lval as hp  # noqa: E402
from exp1_h5_root_numbers import single_prime_root_number_exact  # noqa: E402

GP_EXE = hp.GP_EXE
U_MAX_EXT = 136.0


def build_extended_bessel_tables() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build 75-digit PARI/GP degree-20 Taylor tables on [0.75, 136.0] (covering u_B up to 135)."""
    t0 = time.time()
    n_nodes = int(round((U_MAX_EXT - hp.U_MIN_TAB) / hp.H_TAB)) + 1
    tab_f1 = np.zeros((n_nodes, hp.DEG_TAYLOR + 1, hp.NLIMBS), dtype=np.int64)
    tab_f0 = np.zeros((n_nodes, hp.DEG_TAYLOR + 1, hp.NLIMBS), dtype=np.int64)

    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as tf:
        tmp_bessel = tf.name.replace("\\", "/")
    gp_script = f"""
\\p 75
{{
  my(f = fileopen("{tmp_bessel}", "w"));
  for(m = 0, {n_nodes - 1},
    my(u = (75 + m) / 100);
    filewrite(f, Str(u * besselk(1, u), "|", 2 * besselk(0, u)));
  );
  fileclose(f);
}}
"""
    subprocess.run([GP_EXE, "-q", "-s", "64M"], input=gp_script, text=True, check=True)
    lines = Path(tmp_bessel).read_text(encoding="utf-8").splitlines()
    Path(tmp_bessel).unlink(missing_ok=True)
    assert len(lines) == n_nodes

    for m, line in enumerate(lines):
        s_f1, s_f0 = line.split("|")
        U100 = 75 + m
        a = [0] * (hp.DEG_TAYLOR + 1)
        b = [0] * (hp.DEG_TAYLOR + 1)
        a[0] = hp._parse_gp_decimal_to_scaled_int(s_f1, 240)
        b[0] = hp._parse_gp_decimal_to_scaled_int(s_f0, 240)
        for k in range(hp.DEG_TAYLOR):
            b_prev = b[k - 1] if k >= 1 else 0
            num_a = -(U100 * b[k] + 100 * b_prev)
            den_a = 200 * (k + 1)
            a[k + 1] = -((-num_a + (den_a >> 1)) // den_a) if num_a < 0 else (num_a + (den_a >> 1)) // den_a
            num_b = -100 * (2 * a[k] + k * b[k])
            den_b = U100 * (k + 1)
            b[k + 1] = -((-num_b + (den_b >> 1)) // den_b) if num_b < 0 else (num_b + (den_b >> 1)) // den_b
        for k in range(hp.DEG_TAYLOR + 1):
            tab_f1[m, k, :] = hp._scaled_int_to_limbs180(a[k])
            tab_f0[m, k, :] = hp._scaled_int_to_limbs180(b[k])

    mpmath.mp.dps = 68
    centers = np.zeros((n_nodes, hp.NLIMBS), dtype=np.int64)
    for m in range(n_nodes):
        centers[m, :] = hp.mpf_to_limbs(mpmath.mpf(75 + m) / mpmath.mpf(100))

    print(f"  Built extended 75-digit Taylor-{hp.DEG_TAYLOR} tables ({n_nodes:,} nodes on [0.75, {U_MAX_EXT}]) in {time.time() - t0:.2f}s")
    return tab_f1, tab_f0, centers


@njit
def eval_bessel_fp_ext(
    u: tuple[int, int, int, int, int, int, int],
    tab: np.ndarray,
    centers: np.ndarray,
) -> tuple[int, int, int, int, int, int, int]:
    u_approx = float(u[6]) + float(u[5]) / 1073741824.0
    if u_approx >= 135.99:
        return (0, 0, 0, 0, 0, 0, 0)
    m = int(round((u_approx - 0.75) * 100.0))
    if m < 0:
        m = 0
    elif m >= centers.shape[0]:
        return (0, 0, 0, 0, 0, 0, 0)
    cm = (centers[m, 0], centers[m, 1], centers[m, 2], centers[m, 3], centers[m, 4], centers[m, 5], centers[m, 6])
    delta = hp.fp_sub(u, cm)
    acc = (tab[m, 20, 0], tab[m, 20, 1], tab[m, 20, 2], tab[m, 20, 3], tab[m, 20, 4], tab[m, 20, 5], tab[m, 20, 6])
    for k in range(19, -1, -1):
        ck = (tab[m, k, 0], tab[m, k, 1], tab[m, k, 2], tab[m, k, 3], tab[m, k, 4], tab[m, k, 5], tab[m, k, 6])
        acc = hp.fp_add(hp.fp_mul(acc, delta), ck)
    return acc


@njit(parallel=True)
def sum_tail_180bit_ext(
    c_mat: np.ndarray,
    n_start: int,
    c_scale: tuple[int, int, int, int, int, int, int],
    tab: np.ndarray,
    centers: np.ndarray,
) -> np.ndarray:
    B = c_mat.shape[0] - 1
    nchunks = 128
    partial = np.zeros((nchunks, 4, 7), dtype=np.int64)
    span = B - n_start + 1
    if span <= 0:
        return np.zeros((4, 7), dtype=np.int64)

    for tid in prange(nchunks):
        lo = n_start + (span * tid) // nchunks
        hi = n_start + (span * (tid + 1)) // nchunks
        s0 = (0, 0, 0, 0, 0, 0, 0)
        s1 = (0, 0, 0, 0, 0, 0, 0)
        s2 = (0, 0, 0, 0, 0, 0, 0)
        s3 = (0, 0, 0, 0, 0, 0, 0)
        for n in range(lo, hi):
            a0 = int(c_mat[n, 0])
            a1 = int(c_mat[n, 1])
            a2 = int(c_mat[n, 2])
            a3 = int(c_mat[n, 3])
            if (a0 | a1 | a2 | a3) == 0:
                continue
            sq, inv_n = hp.fp_inv_sqrt_and_inv(n)
            u = hp.fp_mul(c_scale, sq)
            w = hp.fp_mul(eval_bessel_fp_ext(u, tab, centers), inv_n)
            if w[0] == 0 and w[1] == 0 and w[2] == 0 and w[3] == 0 and w[4] == 0 and w[5] == 0 and w[6] == 0:
                continue
            if a0 != 0:
                s0 = hp.fp_add(s0, hp.fp_mul_small_int(w, a0))
            if a1 != 0:
                s1 = hp.fp_add(s1, hp.fp_mul_small_int(w, a1))
            if a2 != 0:
                s2 = hp.fp_add(s2, hp.fp_mul_small_int(w, a2))
            if a3 != 0:
                s3 = hp.fp_add(s3, hp.fp_mul_small_int(w, a3))
        for l in range(7):
            partial[tid, 0, l] = s0[l]
            partial[tid, 1, l] = s1[l]
            partial[tid, 2, l] = s2[l]
            partial[tid, 3, l] = s3[l]

    total = np.zeros((4, 7), dtype=np.int64)
    for j in range(4):
        acc = (0, 0, 0, 0, 0, 0, 0)
        for tid in range(nchunks):
            pt = (
                partial[tid, j, 0], partial[tid, j, 1], partial[tid, j, 2],
                partial[tid, j, 3], partial[tid, j, 4], partial[tid, j, 5], partial[tid, j, 6],
            )
            acc = hp.fp_add(acc, pt)
        for l in range(7):
            total[j, l] = acc[l]
    return total


def eval_component_sums_ext(
    c_mat: np.ndarray,
    sqrt_NL: int,
    t_val: str,
    is_deriv: bool,
    tab1: np.ndarray,
    tab0: np.ndarray,
    centers: np.ndarray,
) -> tuple[list[mpmath.mpf], list[mpmath.mpf], dict]:
    mpmath.mp.dps = 68
    B = c_mat.shape[0] - 1
    ncols = 4
    t_mp = mpmath.mpf(t_val)
    sqN_mp = mpmath.mpf(sqrt_NL)
    if not is_deriv:
        c_plus_mp = 4 * mpmath.pi * mpmath.sqrt(t_mp / sqN_mp)
        c_minus_mp = 4 * mpmath.pi / mpmath.sqrt(t_mp * sqN_mp)
        tab = tab1
    else:
        c_plus_mp = 4 * mpmath.pi / mpmath.sqrt(t_mp * sqN_mp)
        c_minus_mp = 4 * mpmath.pi * mpmath.sqrt(t_mp / sqN_mp)
        tab = tab0

    n_head = min(hp.N_DIRECT, B)
    num_t, den_t = int(round(float(t_val) * 100)), 100
    assert abs(num_t / den_t - float(t_val)) < 1e-12
    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as tf:
        tmp_hd = tf.name.replace("\\", "/")
    if not is_deriv:
        gp_hd = f"""
\\p 72
{{
  my(cp = 4*Pi*sqrt(({num_t}/{den_t})/{sqrt_NL}), cm = 4*Pi/sqrt(({num_t}/{den_t})*{sqrt_NL}), f = fileopen("{tmp_hd}", "w"));
  for(n = 1, {n_head},
    my(sn = sqrt(n), up = cp*sn, um = cm*sn);
    filewrite(f, Str((up*besselk(1, up))/n, "|", (um*besselk(1, um))/n));
  );
  fileclose(f);
}}
"""
    else:
        gp_hd = f"""
\\p 72
{{
  my(cp = 4*Pi/sqrt(({num_t}/{den_t})*{sqrt_NL}), cm = 4*Pi*sqrt(({num_t}/{den_t})/{sqrt_NL}), f = fileopen("{tmp_hd}", "w"));
  for(n = 1, {n_head},
    my(sn = sqrt(n), up = cp*sn, um = cm*sn);
    filewrite(f, Str((2*besselk(0, up))/n, "|", (2*besselk(0, um))/n));
  );
  fileclose(f);
}}
"""
    subprocess.run([GP_EXE, "-q", "-s", "64M"], input=gp_hd, text=True, check=True)
    hd_lines = Path(tmp_hd).read_text(encoding="utf-8").splitlines()
    Path(tmp_hd).unlink(missing_ok=True)
    acc_p240 = [0] * ncols
    acc_m240 = [0] * ncols
    for idx_n, line in enumerate(hd_lines):
        n = idx_n + 1
        row = c_mat[n]
        if not np.any(row):
            continue
        sp_s, sm_s = line.split("|")
        wp240 = hp._parse_gp_decimal_to_scaled_int(sp_s, 240)
        wm240 = hp._parse_gp_decimal_to_scaled_int(sm_s, 240)
        for j in range(ncols):
            rj = int(row[j])
            if rj != 0:
                acc_p240[j] += rj * wp240
                acc_m240[j] += rj * wm240
    scale240 = mpmath.mpf(2) ** 240
    head_p = [mpmath.mpf(acc_p240[j]) / scale240 for j in range(ncols)]
    head_m = [mpmath.mpf(acc_m240[j]) / scale240 for j in range(ncols)]

    c_p_tup = tuple(int(x) for x in hp.mpf_to_limbs(c_plus_mp))
    c_m_tup = tuple(int(x) for x in hp.mpf_to_limbs(c_minus_mp))
    u_first_tail = float(min(c_plus_mp, c_minus_mp) * mpmath.sqrt(n_head + 1))
    assert u_first_tail >= hp.U_MIN_TAB, f"u_first_tail={u_first_tail} < {hp.U_MIN_TAB}"

    tail_p_limbs = sum_tail_180bit_ext(c_mat, n_head + 1, c_p_tup, tab, centers)
    tail_m_limbs = sum_tail_180bit_ext(c_mat, n_head + 1, c_m_tup, tab, centers)

    tot_p = [head_p[j] + hp.limbs_to_mpf(tail_p_limbs[j]) for j in range(ncols)]
    tot_m = [head_m[j] + hp.limbs_to_mpf(tail_m_limbs[j]) for j in range(ncols)]

    # Rigorous Hankel tail bound with conservative C_0 = 106 (valid unconditionally on Q(sqrt(-19)) since |a_n|/n < 15.74 < 106 [PROVED])
    uB_p = c_plus_mp * mpmath.sqrt(B)
    uB_m = c_minus_mp * mpmath.sqrt(B)
    if not is_deriv:
        tb_p = (212 / (c_plus_mp ** 2)) * mpmath.sqrt(mpmath.pi / 2) * (1 + mpmath.mpf(3) / (8 * uB_p)) * mpmath.gammainc(mpmath.mpf("2.5"), uB_p)
        tb_m = (212 / (c_minus_mp ** 2)) * mpmath.sqrt(mpmath.pi / 2) * (1 + mpmath.mpf(3) / (8 * uB_m)) * mpmath.gammainc(mpmath.mpf("2.5"), uB_m)
    else:
        tb_p = (424 / (c_plus_mp ** 2)) * mpmath.sqrt(mpmath.pi / 2) * mpmath.gammainc(mpmath.mpf("1.5"), uB_p)
        tb_m = (424 / (c_minus_mp ** 2)) * mpmath.sqrt(mpmath.pi / 2) * mpmath.gammainc(mpmath.mpf("1.5"), uB_m)
    rigorous_bound = float(tb_p + tb_m)

    meta = {
        "t": t_val,
        "B": B,
        "u_B_plus": round(float(uB_p), 4),
        "u_B_minus": round(float(uB_m), 4),
        "rigorous_truncation_bound": rigorous_bound,
    }
    return tot_p, tot_m, meta


def verify_base_field_571b1() -> dict:
    gp = r"""
{
  my(E = ellinit([0, 1, 1, -4, 2]));
  my(gr = ellglobalred(E));
  my(rkE = ellrank(E));
  my(Ed = ellminimalmodel(elltwist(E, -19)));
  my(P3 = ellheegner(Ed));
  my(tE = elltors(E)[1], tEd = elltors(Ed)[1]);
  my(pSP = x^10 - x^9 + 5*x^8 - 11*x^7 + 19*x^6 - 36*x^5 + 52*x^4 - 60*x^3 + 77*x^2 - 68*x + 23);
  my(nfSP = nfinit(pSP));
  my(ESP = ellinit([0, 1, 1, -4, 2], nfSP));
  my(tSP = elltors(ESP)[1]);
  printf("BASE571|N=%d|a571=%d|a5=%d|wE=%d|wEd=%d|rkE=%s|gensE=%s|tE=%d|tEd=%d|tH_p5sq=%d|P3_on_Ed=%d|L_Ed_1=%.12e|Lp_Ed_1=%.12f\n",
         gr[1], ellap(E, 571), ellap(E, 5), ellrootno(E), ellrootno(Ed), Str(rkE[1..2]), Str(rkE[4]),
         tE, tEd, tSP, ellisoncurve(Ed, P3), abs(lfun(Ed, 1)), real(lfun(Ed, 1, 1)));
}
quit;
"""
    out = subprocess.run([GP_EXE, "-q", "-s", "256M"], input=gp, text=True, capture_output=True, check=True).stdout.strip()
    line = [l for l in out.splitlines() if l.startswith("BASE571|")][0]
    kv = dict(tok.split("=", 1) for tok in line.split("|")[1:])
    assert kv["N"] == "571" and kv["a571"] == "1" and kv["a5"] == "-2"
    assert kv["wE"] == "1" and kv["wEd"] == "-1"
    assert kv["rkE"] == "[2, 2]" and kv["P3_on_Ed"] == "1"
    assert kv["tE"] == "1" and kv["tEd"] == "1" and kv["tH_p5sq"] == "1"
    print(f"  [PROVED] Base-field 571b1 over F = Q(sqrt(-19)): {kv}")
    return kv


def load_task0_pari_crosscheck() -> dict[int, tuple[mpmath.mpc, float]]:
    log_path = OUT_DIR / "exp1_h5_pari_lfun_crosscheck.log"
    if not log_path.exists():
        return {}
    out = {}
    for line in log_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("AUDIT|571b1|"):
            kv = dict(tok.split("=", 1) for tok in line.split("|")[2:])
            k = int(kv["k"])
            mpmath.mp.dps = 68
            lp = mpmath.mpc(mpmath.mpf(kv["Lp1_re"].replace(" ", "")), mpmath.mpf(kv["Lp1_im"].replace(" ", "")))
            l1 = float(kv["abs_L1"].replace(" ", ""))
            out[k] = (lp, l1)
    return out


def main() -> None:
    t0 = time.time()
    B = 28_000_000
    sqrt_NL = 571 * 19 * 25
    assert sqrt_NL == 271_225

    print("=== TASK 4(1): PAIRED 571b1 / H_{p_5^2} (chi_{p_5}^k) 45+-DIGIT CERTIFICATE ===")
    base_info = verify_base_field_571b1()

    # 1. Exact proved root numbers w(571b1/F, chi_{p_5}^k) = exp(2*pi*i * {39, 23, 27, 11}/50)
    sp_roots = [single_prime_root_number_exact(571, 1, 19, 5, 5, 1, -1, k=k) for k in (1, 2, 3, 4)]
    expected_phases = {1: "39/50", 2: "23/50", 3: "27/50", 4: "11/50"}
    for r in sp_roots:
        k = r["k"]
        assert r["global_phase_50ths"] == expected_phases[k], f"Root phase mismatch at k={k}: {r['global_phase_50ths']}"
        assert not r["is_plus_or_minus_one"]
        print(f"  [PROVED] k={k}: w(571b1/F, chi_{{p_5}}^{k}) = exp(2*pi*i * {r['global_phase_50ths']}) != +-1 [UNFORCED]")

    # 2. Build extended 180-bit Bessel tables & exact Z[zeta_5] coefficients up to B = 28,000,000
    tab1, tab0, centers = build_extended_bessel_tables()
    primes, ap_primes = hp.fetch_primes_and_ap_parallel([0, 1, 1, -4, 2], B, n_workers=16)

    t_an = time.time()
    c_sp = hp.build_exact_an_z5_singleprime(B, primes, ap_primes, 571, 19, 5, 1, -1)
    assert c_sp[0, 0] == 0
    # Verify fingerprint (b): a_5 = a_5(571b1) * zeta_5 = -2 * zeta_5 -> row [0, -2, 0, 0]
    assert list(map(int, c_sp[5])) == [0, -2, 0, 0], f"Unexpected a_5 row: {c_sp[5]}"
    print(f"  Built exact int32 Z[zeta_5] a_n[1..{B:,}] in {time.time() - t_an:.2f}s (a_5 = {list(map(int, c_sp[5]))})")

    l1_cols = {}
    l1_meta = {}
    for tv in ("0.95", "1.00", "1.05"):
        sp_c, sm_c, meta = eval_component_sums_ext(c_sp, sqrt_NL, tv, False, tab1, tab0, centers)
        l1_cols[tv] = (sp_c, sm_c)
        l1_meta[tv] = meta

    lp_cols = {}
    lp_meta = {}
    for tv in ("1.00", "1.05"):
        dp_c, dm_c, meta = eval_component_sums_ext(c_sp, sqrt_NL, tv, True, tab1, tab0, centers)
        lp_cols[tv] = (dp_c, dm_c)
        lp_meta[tv] = meta

    del c_sp

    pari_ref = load_task0_pari_crosscheck()
    mpmath.mp.dps = 68
    exact_phases_50 = {1: 39, 2: 23, 3: 27, 4: 11}
    conj_results = {}
    for k in (1, 2, 3, 4):
        num50 = exact_phases_50[k]
        wk = mpmath.expjpi(mpmath.mpf(2 * num50) / mpmath.mpf(50))
        l1_by_t = {}
        for tv in ("0.95", "1.00", "1.05"):
            sp_k = hp.combine_z5(l1_cols[tv][0], k, conjugate_an=False)
            sm_k = hp.combine_z5(l1_cols[tv][1], k, conjugate_an=True)
            l1_by_t[tv] = sp_k + wk * sm_k

        lp_by_t = {}
        for tv in ("1.00", "1.05"):
            dp_k = hp.combine_z5(lp_cols[tv][0], k, conjugate_an=False)
            dm_k = hp.combine_z5(lp_cols[tv][1], k, conjugate_an=True)
            lp_by_t[tv] = dp_k - wk * dm_k

        abs_095 = float(abs(l1_by_t["0.95"]))
        abs_100 = float(abs(l1_by_t["1.00"]))
        abs_105 = float(abs(l1_by_t["1.05"]))
        lp_100 = lp_by_t["1.00"]
        lp_diff = float(abs(lp_by_t["1.05"] - lp_100))

        # Proved tail bound must be < 1e-45 across all three t values, and observed |L(1)| well below bound
        assert l1_meta["1.00"]["rigorous_truncation_bound"] < 1e-46
        assert l1_meta["0.95"]["rigorous_truncation_bound"] < 1e-45
        assert l1_meta["1.05"]["rigorous_truncation_bound"] < 1e-45
        assert abs_100 < 1e-47 and abs_095 < 1e-46 and abs_105 < 1e-46
        assert lp_diff < 1e-47

        pari_lp_diff = None
        if k in pari_ref:
            pari_lp_diff = float(abs(lp_100 - pari_ref[k][0]))
            pari_lp_rel = pari_lp_diff / float(abs(lp_100))
            assert pari_lp_rel < 1e-37, f"PARI lfun cross-check relative mismatch at k={k}: {pari_lp_rel}"

        print(
            f"  k={k} (w=e^(2pi i*{num50}/50)): |L(1;0.95)|={abs_095:.3e}, |L(1;1.00)|={abs_100:.3e}, |L(1;1.05)|={abs_105:.3e} "
            f"(bound@1.00={l1_meta['1.00']['rigorous_truncation_bound']:.2e})"
        )
        print(
            f"     L'(1;1.00) = {mpmath.nstr(lp_100.real, 47)} + ({mpmath.nstr(lp_100.imag, 47)})*I "
            f"| |L'(1.05)-L'(1.00)|={lp_diff:.2e} | PARI_diff={pari_lp_diff}"
        )

        conj_results[f"k={k}"] = {
            "exact_root_number_phase_50ths": f"{num50}/50",
            "L1_abs_by_t": {"0.95": abs_095, "1.00": abs_100, "1.05": abs_105},
            "L1_t1_real_imag_48digits": [mpmath.nstr(l1_by_t["1.00"].real, 48), mpmath.nstr(l1_by_t["1.00"].imag, 48)],
            "Lprime1_t1_real_imag_48digits": [mpmath.nstr(lp_100.real, 48), mpmath.nstr(lp_100.imag, 48)],
            "Lprime1_abs_48digits": mpmath.nstr(abs(lp_100), 48),
            "Lprime1_feq_diff_t100_vs_t105": lp_diff,
            "task0_native_pari_lfun_Lprime_diff": pari_lp_diff,
        }

    receipt = {
        "task": "4_1_paired_571b1_H_p5sq_singleprime_certificate",
        "curve": "571b1",
        "ainvs": [0, 1, 1, -4, 2],
        "field": "Q(sqrt(-19))",
        "extension": "H_{p_5^2} (conductor p_5^2, norm 25, non-Galois deg 10, no deg-5 subfield; STRICTLY SEGREGATED from H_5^+ / K_5)",
        "character": "chi_{p_5}^k (k = 1, 2, 3, 4)",
        "codex_84b321f_relation": "Codex ray.gp evaluates chi_{pbar_5}^{-k} = tau * chi_{p_5}^{5-k} (phases {11, 27, 23, 39}/50), giving the identical induced degree-4 L-series via Ind_F^Q(tau * psi) ~= Ind_F^Q(psi)",
        "sqrt_N_L": sqrt_NL,
        "B": B,
        "base_field_verification": base_info,
        "exact_root_numbers_k1_to_4": sp_roots,
        "truncation_bounds_L1": l1_meta,
        "truncation_bounds_Lprime1": lp_meta,
        "conjugates": conj_results,
        "rank_summary": {
            "rk_an_571b1_over_H_p5sq": 7,
            "rk_an_tag": "[VERIFIED NUMERICALLY]",
            "nonzero_plateau_above_proved_bound": "[FALSIFIED]",
            "rk_alg_571b1_over_H_p5sq": 7,
            "rk_alg_tag": "[CONJECTURE / LEAD]",
        },
        "elapsed_s": round(time.time() - t0, 3),
    }
    out_path = OUT_DIR / "exp4_571b1_h5_singleprime_cert.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"\nSaved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
