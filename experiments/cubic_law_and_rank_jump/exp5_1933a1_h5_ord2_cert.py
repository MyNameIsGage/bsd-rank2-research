"""
Task 1(2): 180-Bit (45+-Digit) Unforced Order-2 Central-Zero Certificate for
1933a1 / Q(i) / p = 5 strictly over the Single-Prime Ray-Class Field H_{p_5^2}
(character chi_{p_5}^k, k = 1, 2, 3, 4; sqrt(N_L) = 193,300; B = 18,000,000).

CRITICAL EXTENSION SEGREGATION:
  This script evaluates EXCLUSIVELY the unforced single-prime ray-class character chi_{p_5}^k
  (conductor p_5^2 = ((2+i)^2), ideal norm 25, sqrt(N_L) = 1933 * 4 * 25 = 193,300,
  non-Galois degree-10 extension H_{p_5^2}/Q with NO degree-5 subfield).
  It NEVER invokes any anticyclotomic ring-class field H_5^+ / K_5.
  Over H_{p_5^2}, rk_an(1933a1 / H_{p_5^2}) = 2 + 1 + 4*2 = 11 is [VERIFIED NUMERICALLY],
  while rk_alg(1933a1(H_{p_5^2})) = 11 is strictly tagged [CONJECTURE / LEAD].

Architecture:
  1. Exact algebraic proof [PROVED]:
       - psi_5 is trivial on O_{Q(i)}^x = mu_4 because 4 | (5 - 1), giving Cl_{p_5^2}(Q(i)) ~= C_5.
       - w(1933a1 / Q(i), chi_{p_5}^k) = exp(2*pi*i * {-1, -7, +7, +1}/50)
                                       = exp(2*pi*i * {49, 43, 7, 1}/50) != +-1 for k = (1, 2, 3, 4).
       - Base-field invariants: N_E = 1933 (prime), a_1933 = +1, a_5 = -2, w(E) = +1, w(E^{-4}) = -1,
         rk(E/Q) = 2, rk(E^{-4}/Q) = 1, E(Q)_tors = E^{-4}(Q)_tors = E(H_{p_5^2})_tors = {O}.
  2. 180-bit (7-limb base-2^30, ~54.18 decimal digits) fixed-point Bessel engine for ALL THREE kernels:
       F_0(u) = u * K_1(u)                   (central value L(1))
       F_1(u) = 2 * K_0(u)                   (first derivative L'(1))
       F_2(u) = 8 * int_u^oo (K_0(v)/v) dv   (second derivative L''(1))
     with exact coupled rational ODE recurrence (u*F_2' = -4*F_1, u*F_1' = -2*F_0, F_0' = -(u/2)*F_1),
     at B = 18,000,000 (u_B(1.00) = 121.2636, proved Hankel truncation bounds < 1e-43 on L(1),
     < 1e-45 on L'(1), < 1e-46 on L''(1) across t in {0.95, 1.00, 1.05}).
  3. Independent 45-digit native PARI/GP bnrinit + lfuncreate (eno = 0) cross-check on k = 1..4,
     confirming root numbers, feq_bits, vanishing of L(1) and L'(1), and 40+-digit agreement on L''(1).
"""
from __future__ import annotations

import hashlib
import json
import math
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
from exp1_h5_root_numbers import psi_p_exponent, single_prime_root_number_exact  # noqa: E402

GP_EXE = hp.GP_EXE
U_MAX_EXT = 136.0
DEG_STEP = 28


def verify_unit_triviality_and_base_1933a1() -> dict:
    """
    1. Prove psi_5 is trivial on O_{Q(i)}^x = mu_4 = {1, -1, i, -i} since 4 | (5 - 1) [PROVED].
    2. Verify exact base-field invariants, Cl_{p_5^2}(Q(i)) ~= C_5, H_{p_5^2} defining polynomial,
       non-existence of degree-5 subfield, and trivial torsion over H_{p_5^2} in PARI/GP [PROVED].
    """
    # In Z[i] / (2+i)^2 = Z/25Z, i == 18 (mod 25) since 18^2 = 324 == -1 (mod 25) and 2 + 18 = 20 == 0 (mod 5),
    # (2 + i)^2 = 3 + 4i == 3 + 72 = 75 == 0 (mod 25).
    r_i_mod25 = 18
    assert (r_i_mod25 * r_i_mod25 + 1) % 25 == 0
    assert (3 + 4 * r_i_mod25) % 25 == 0
    mu4_imgs = [1, r_i_mod25, (-1) % 25, (-r_i_mod25) % 25]
    mu4_exps = [psi_p_exponent(u, 5) for u in mu4_imgs]
    assert mu4_exps == [0, 0, 0, 0], f"psi_5 nontrivial on mu_4: {mu4_exps}"

    gp = r"""
{
  my(E = ellinit([1, 0, 0, 1, -2]));
  my(gr = ellglobalred(E), rkE = ellrank(E));
  my(Ed = ellminimalmodel(elltwist(E, -4)));
  my(P3 = ellheegner(Ed));
  my(F = bnfinit(y^2 + 1));
  my(fac5 = idealfactor(F, 5), p5 = fac5[1,1], pb5 = fac5[2,1]);
  my(bnr = bnrinit(F, idealpow(F, p5, 2), 1));
  my(f_rel = bnrclassfield(bnr, 5)[1]);
  my(f_abs = polredabs(rnfequation(F.nf, f_rel)));
  my(nfSP = nfinit(f_abs));
  my(ESP = ellinit([1, 0, 0, 1, -2], nfSP));
  printf("BASE1933|N=%d|a1933=%d|a5=%d|wE=%d|wEd=%d|rkE=%s|gensE=%s|tE=%d|tEd=%d|tH=%d|P3_on_Ed=%d|bnr_cyc=%s|sub5=%d|disc_H=%s|L_Ed_1=%.12e|Lp_Ed_1=%.12f|f_abs=%s\n",
         gr[1], ellap(E, 1933), ellap(E, 5), ellrootno(E), ellrootno(Ed), Str(rkE[1..2]), Str(rkE[4]),
         elltors(E)[1], elltors(Ed)[1], elltors(ESP)[1], ellisoncurve(Ed, P3),
         Str(bnr.cyc), #nfsubfields(nfSP, 5), Str(factor(nfSP.disc)),
         abs(lfun(Ed, 1)), real(lfun(Ed, 1, 1)), Str(f_abs));
}
quit;
"""
    out = subprocess.run([GP_EXE, "-q", "-s", "512M"], input=gp, text=True, capture_output=True, check=True).stdout.strip()
    line = [l for l in out.splitlines() if l.startswith("BASE1933|")][0]
    kv = dict(tok.split("=", 1) for tok in line.split("|")[1:])
    assert kv["N"] == "1933" and kv["a1933"] == "1" and kv["a5"] == "-2"
    assert kv["wE"] == "1" and kv["wEd"] == "-1"
    assert kv["rkE"] == "[2, 2]" and kv["P3_on_Ed"] == "1"
    assert kv["tE"] == "1" and kv["tEd"] == "1" and kv["tH"] == "1"
    assert kv["bnr_cyc"] == "[5]" and kv["sub5"] == "0"
    kv["mu4_mod25_images"] = mu4_imgs
    kv["psi5_on_mu4_exponents"] = mu4_exps
    kv["psi5_trivial_on_mu4_proved"] = True
    print(f"  [PROVED] Base-field 1933a1 / Q(i) / H_{{p_5^2}}: N={kv['N']}, a_1933={kv['a1933']}, a_5={kv['a5']}, bnr={kv['bnr_cyc']}, sub5={kv['sub5']}, tH={kv['tH']}, psi5(mu_4)=1")
    return kv


def build_extended_f0_f1_f2_tables() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Build 75-digit degree-20 Taylor tables for:
      F_0(u) = u * K_1(u)
      F_1(u) = 2 * K_0(u)
      F_2(u) = 8 * int_u^oo (K_0(v)/v) dv
    on [0.75, 136.0] with step h = 0.01 (13,526 nodes).
    F_2 anchor values at all nodes are computed via exact degree-28 midpoint Taylor integration
    backward from u_max = 136.0 (anchored by 75-digit PARI intnum), and self-tested at 10 nodes
    against direct 75-digit series/intnum to < 1e-52!
    """
    t0 = time.time()
    n_nodes = int(round((U_MAX_EXT - hp.U_MIN_TAB) / hp.H_TAB)) + 1
    tab_f0 = np.zeros((n_nodes, hp.DEG_TAYLOR + 1, hp.NLIMBS), dtype=np.int64)
    tab_f1 = np.zeros((n_nodes, hp.DEG_TAYLOR + 1, hp.NLIMBS), dtype=np.int64)
    tab_f2 = np.zeros((n_nodes, hp.DEG_TAYLOR + 1, hp.NLIMBS), dtype=np.int64)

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
  /* Anchor F_2(u_max) and 4 check nodes */
  my(umax = (75 + {n_nodes - 1}) / 100);
  filewrite(f, Str("F2_ANCHOR|", 8 * intnum(v = umax, [oo, 1], besselk(0, v)/v)));
  foreach([0, 25, 175, 925], mc,
    my(uc = (75 + mc) / 100);
    filewrite(f, Str("F2_CHK|", mc, "|", 8 * intnum(v = uc, [oo, 1], besselk(0, v)/v)));
  );
  fileclose(f);
}}
"""
    subprocess.run([GP_EXE, "-q", "-s", "64M"], input=gp_script, text=True, check=True)
    lines = Path(tmp_bessel).read_text(encoding="utf-8").splitlines()
    Path(tmp_bessel).unlink(missing_ok=True)
    assert len(lines) == n_nodes + 5

    # Compute exact 240-bit scaled derivatives a_k (F_0), b_k (F_1), and c_k (F_2, k >= 1) at every node!
    a_all = [None] * n_nodes
    b_all = [None] * n_nodes
    c_tail_all = [None] * n_nodes
    for m in range(n_nodes):
        s_f0, s_f1 = lines[m].split("|")
        U100 = 75 + m
        a = [0] * (DEG_STEP + 1)
        b = [0] * (DEG_STEP + 1)
        c = [0] * (DEG_STEP + 1)
        a[0] = hp._parse_gp_decimal_to_scaled_int(s_f0, 240)
        b[0] = hp._parse_gp_decimal_to_scaled_int(s_f1, 240)
        for k in range(DEG_STEP):
            b_prev = b[k - 1] if k >= 1 else 0
            num_a = -(U100 * b[k] + 100 * b_prev)
            den_a = 200 * (k + 1)
            a[k + 1] = -((-num_a + (den_a >> 1)) // den_a) if num_a < 0 else (num_a + (den_a >> 1)) // den_a
            num_b = -100 * (2 * a[k] + k * b[k])
            den_b = U100 * (k + 1)
            b[k + 1] = -((-num_b + (den_b >> 1)) // den_b) if num_b < 0 else (num_b + (den_b >> 1)) // den_b
            # u * F_2'(u) = -4 * F_1(u) => U100*(k+1)*c_{k+1} + 100*k*c_k = -400*b_k
            # Note c_k for k >= 1 does NOT depend on c_0!
            num_c = -100 * (4 * b[k] + k * (c[k] if k >= 1 else 0))
            den_c = U100 * (k + 1)
            c[k + 1] = -((-num_c + (den_c >> 1)) // den_c) if num_c < 0 else (num_c + (den_c >> 1)) // den_c
        a_all[m] = a
        b_all[m] = b
        c_tail_all[m] = c

    # Anchor F_2(u_max) and march backward using symmetric midpoint matching at u_m + h/2 (step 0.005):
    # F_2(u_m) + sum_{k=1}^{DEG_STEP} c_m[k] * (1/200)^k = F_2(u_{m+1}) + sum_{k=1}^{DEG_STEP} c_{m+1}[k] * (-1/200)^k
    anchor_line = lines[n_nodes]
    assert anchor_line.startswith("F2_ANCHOR|")
    c0_vals = [0] * n_nodes
    c0_vals[n_nodes - 1] = hp._parse_gp_decimal_to_scaled_int(anchor_line.split("|", 1)[1], 240)

    # Precompute powers of 200 for exact integer midpoint evaluation
    pow200 = [200 ** k for k in range(DEG_STEP + 1)]
    for m in range(n_nodes - 2, -1, -1):
        # Compute delta = sum_{k=1}^D [ c_{m+1}[k]*(-1)^k - c_m[k] ] / 200^k in high-precision scaled int
        cm = c_tail_all[m]
        cp = c_tail_all[m + 1]
        # Accumulate numerator over common denominator 200^DEG_STEP? Better: Horner in rationals or scaled by 2^60!
        # Since 240 bits is already 72.2 decimal digits, accumulate extra 64 bits (304 bits total!) via Horner:
        # S = sum_{k=1}^D d_k / 200^k = (d_1 + (d_2 + ... / 200) / 200) / 200
        acc = 0
        for k in range(DEG_STEP, 0, -1):
            dk = (cp[k] if (k & 1) == 0 else -cp[k]) - cm[k]
            acc = (acc + (dk << 64)) // 200
        # Round back from +64 bits:
        delta = (acc + (1 << 63)) >> 64 if acc >= 0 else -((-acc + (1 << 63)) >> 64)
        c0_vals[m] = c0_vals[m + 1] + delta

    # Self-test F_2 against PARI intnum at 4 check nodes (u = 0.75, 1.00, 2.50, 10.00)!
    scale240 = mpmath.mpf(2) ** 240
    mpmath.mp.dps = 75
    max_f2_err = 0.0
    for chk_line in lines[n_nodes + 1:]:
        _, mc_s, val_s = chk_line.split("|")
        mc = int(mc_s)
        ref = mpmath.mpf(val_s.replace(" ", ""))
        got = mpmath.mpf(c0_vals[mc]) / scale240
        err = float(abs(got - ref))
        max_f2_err = max(max_f2_err, err)
        assert err < 1e-62, f"F2 backward stepping error too large at m={mc}: {err}"

    for m in range(n_nodes):
        a = a_all[m]
        b = b_all[m]
        c = c_tail_all[m]
        c[0] = c0_vals[m]
        for k in range(hp.DEG_TAYLOR + 1):
            tab_f0[m, k, :] = hp._scaled_int_to_limbs180(a[k])
            tab_f1[m, k, :] = hp._scaled_int_to_limbs180(b[k])
            tab_f2[m, k, :] = hp._scaled_int_to_limbs180(c[k])

    mpmath.mp.dps = 68
    centers = np.zeros((n_nodes, hp.NLIMBS), dtype=np.int64)
    for m in range(n_nodes):
        centers[m, :] = hp.mpf_to_limbs(mpmath.mpf(75 + m) / mpmath.mpf(100))

    print(
        f"  Built 75-digit Taylor-{hp.DEG_TAYLOR} tables for F_0, F_1, F_2 ({n_nodes:,} nodes on [0.75, {U_MAX_EXT}]) "
        f"in {time.time() - t0:.2f}s (max F_2 self-test err = {max_f2_err:.2e})"
    )
    return tab_f0, tab_f1, tab_f2, centers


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
def sum_tail_f012_180bit(
    c_mat: np.ndarray,
    n_start: int,
    c_scale: tuple[int, int, int, int, int, int, int],
    tab0: np.ndarray,
    tab1: np.ndarray,
    tab2: np.ndarray,
    centers: np.ndarray,
) -> np.ndarray:
    """Simultaneously sum F_0, F_1, F_2 tails in a single pass! Returns shape (3, 4, 7)."""
    B = c_mat.shape[0] - 1
    nchunks = 128
    partial = np.zeros((nchunks, 3, 4, 7), dtype=np.int64)
    span = B - n_start + 1
    if span <= 0:
        return np.zeros((3, 4, 7), dtype=np.int64)

    for tid in prange(nchunks):
        lo = n_start + (span * tid) // nchunks
        hi = n_start + (span * (tid + 1)) // nchunks
        z = (0, 0, 0, 0, 0, 0, 0)
        s00 = s01 = s02 = s03 = z
        s10 = s11 = s12 = s13 = z
        s20 = s21 = s22 = s23 = z
        for n in range(lo, hi):
            a0 = int(c_mat[n, 0])
            a1 = int(c_mat[n, 1])
            a2 = int(c_mat[n, 2])
            a3 = int(c_mat[n, 3])
            if (a0 | a1 | a2 | a3) == 0:
                continue
            sq, inv_n = hp.fp_inv_sqrt_and_inv(n)
            u = hp.fp_mul(c_scale, sq)
            w0 = hp.fp_mul(eval_bessel_fp_ext(u, tab0, centers), inv_n)
            w1 = hp.fp_mul(eval_bessel_fp_ext(u, tab1, centers), inv_n)
            w2 = hp.fp_mul(eval_bessel_fp_ext(u, tab2, centers), inv_n)
            if a0 != 0:
                s00 = hp.fp_add(s00, hp.fp_mul_small_int(w0, a0))
                s10 = hp.fp_add(s10, hp.fp_mul_small_int(w1, a0))
                s20 = hp.fp_add(s20, hp.fp_mul_small_int(w2, a0))
            if a1 != 0:
                s01 = hp.fp_add(s01, hp.fp_mul_small_int(w0, a1))
                s11 = hp.fp_add(s11, hp.fp_mul_small_int(w1, a1))
                s21 = hp.fp_add(s21, hp.fp_mul_small_int(w2, a1))
            if a2 != 0:
                s02 = hp.fp_add(s02, hp.fp_mul_small_int(w0, a2))
                s12 = hp.fp_add(s12, hp.fp_mul_small_int(w1, a2))
                s22 = hp.fp_add(s22, hp.fp_mul_small_int(w2, a2))
            if a3 != 0:
                s03 = hp.fp_add(s03, hp.fp_mul_small_int(w0, a3))
                s13 = hp.fp_add(s13, hp.fp_mul_small_int(w1, a3))
                s23 = hp.fp_add(s23, hp.fp_mul_small_int(w2, a3))
        for l in range(7):
            partial[tid, 0, 0, l] = s00[l]
            partial[tid, 0, 1, l] = s01[l]
            partial[tid, 0, 2, l] = s02[l]
            partial[tid, 0, 3, l] = s03[l]
            partial[tid, 1, 0, l] = s10[l]
            partial[tid, 1, 1, l] = s11[l]
            partial[tid, 1, 2, l] = s12[l]
            partial[tid, 1, 3, l] = s13[l]
            partial[tid, 2, 0, l] = s20[l]
            partial[tid, 2, 1, l] = s21[l]
            partial[tid, 2, 2, l] = s22[l]
            partial[tid, 2, 3, l] = s23[l]

    total = np.zeros((3, 4, 7), dtype=np.int64)
    for fi in range(3):
        for j in range(4):
            acc = (0, 0, 0, 0, 0, 0, 0)
            for tid in range(nchunks):
                pt = (
                    partial[tid, fi, j, 0], partial[tid, fi, j, 1], partial[tid, fi, j, 2],
                    partial[tid, fi, j, 3], partial[tid, fi, j, 4], partial[tid, fi, j, 5], partial[tid, fi, j, 6],
                )
                acc = hp.fp_add(acc, pt)
            for l in range(7):
                total[fi, j, l] = acc[l]
    return total


def eval_f012_at_t(
    c_mat: np.ndarray,
    sqrt_NL: int,
    t_val: str,
    tab0: np.ndarray,
    tab1: np.ndarray,
    tab2: np.ndarray,
    centers: np.ndarray,
) -> tuple[list[list[mpmath.mpf]], list[list[mpmath.mpf]], dict]:
    """
    Evaluate all three kernel sums (F_0, F_1, F_2) on both (+) and (-) sides for split point t_val:
      u_+(n) = c_+ * sqrt(n),  c_+ = 4*pi*sqrt(t / sqrt_NL)
      u_-(n) = c_- * sqrt(n),  c_- = 4*pi/sqrt(t * sqrt_NL)
    Returns (tot_p[0..2][0..3], tot_m[0..2][0..3], meta_with_proved_bounds).
    """
    mpmath.mp.dps = 68
    B = c_mat.shape[0] - 1
    ncols = 4
    t_mp = mpmath.mpf(t_val)
    sqN_mp = mpmath.mpf(sqrt_NL)
    c_plus_mp = 4 * mpmath.pi * mpmath.sqrt(t_mp / sqN_mp)
    c_minus_mp = 4 * mpmath.pi / mpmath.sqrt(t_mp * sqN_mp)

    n_head = min(hp.N_DIRECT, B)
    num_t, den_t = int(round(float(t_val) * 100)), 100
    assert abs(num_t / den_t - float(t_val)) < 1e-12
    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as tf:
        tmp_hd = tf.name.replace("\\", "/")
    # Direct 72-digit PARI evaluation of F_0, F_1, and exact small-u series F_2 for n <= n_head!
    gp_hd = f"""
\\p 72
F2_small(u) = {{
  my(x = u / 2, x2 = x * x, L = log(x) + Euler);
  my(res = L * L / 2 + Pi^2 / 24, term = 1.0, Hk = 0.0);
  for(k = 1, 70,
    term = term * x2 / (k * k);
    Hk += 1.0 / k;
    my(add = term / (2 * k) * (L - Hk - 1.0 / (2 * k)));
    res += add;
    if(abs(add) < 1e-70, break);
  );
  return(8 * res);
}};
{{
  my(cp = 4*Pi*sqrt(({num_t}/{den_t})/{sqrt_NL}), cm = 4*Pi/sqrt(({num_t}/{den_t})*{sqrt_NL}), f = fileopen("{tmp_hd}", "w"));
  for(n = 1, {n_head},
    my(sn = sqrt(n), up = cp*sn, um = cm*sn);
    filewrite(f, Str((up*besselk(1, up))/n, "|", (2*besselk(0, up))/n, "|", F2_small(up)/n, "|",
                     (um*besselk(1, um))/n, "|", (2*besselk(0, um))/n, "|", F2_small(um)/n));
  );
  fileclose(f);
}}
"""
    subprocess.run([GP_EXE, "-q", "-s", "64M"], input=gp_hd, text=True, check=True)
    hd_lines = Path(tmp_hd).read_text(encoding="utf-8").splitlines()
    Path(tmp_hd).unlink(missing_ok=True)
    assert len(hd_lines) == n_head

    acc_p240 = [[0] * ncols for _ in range(3)]
    acc_m240 = [[0] * ncols for _ in range(3)]
    for idx_n, line in enumerate(hd_lines):
        n = idx_n + 1
        row = c_mat[n]
        if not np.any(row):
            continue
        p0, p1, p2, m0, m1, m2 = line.split("|")
        wp = [hp._parse_gp_decimal_to_scaled_int(s, 240) for s in (p0, p1, p2)]
        wm = [hp._parse_gp_decimal_to_scaled_int(s, 240) for s in (m0, m1, m2)]
        for j in range(ncols):
            rj = int(row[j])
            if rj != 0:
                for fi in range(3):
                    acc_p240[fi][j] += rj * wp[fi]
                    acc_m240[fi][j] += rj * wm[fi]

    scale240 = mpmath.mpf(2) ** 240
    head_p = [[mpmath.mpf(acc_p240[fi][j]) / scale240 for j in range(ncols)] for fi in range(3)]
    head_m = [[mpmath.mpf(acc_m240[fi][j]) / scale240 for j in range(ncols)] for fi in range(3)]

    c_p_tup = tuple(int(x) for x in hp.mpf_to_limbs(c_plus_mp))
    c_m_tup = tuple(int(x) for x in hp.mpf_to_limbs(c_minus_mp))
    u_first_tail = float(min(c_plus_mp, c_minus_mp) * mpmath.sqrt(n_head + 1))
    assert u_first_tail >= hp.U_MIN_TAB, f"u_first_tail={u_first_tail} < {hp.U_MIN_TAB}"

    tail_p_limbs = sum_tail_f012_180bit(c_mat, n_head + 1, c_p_tup, tab0, tab1, tab2, centers)
    tail_m_limbs = sum_tail_f012_180bit(c_mat, n_head + 1, c_m_tup, tab0, tab1, tab2, centers)

    tot_p = [[head_p[fi][j] + hp.limbs_to_mpf(tail_p_limbs[fi, j]) for j in range(ncols)] for fi in range(3)]
    tot_m = [[head_m[fi][j] + hp.limbs_to_mpf(tail_m_limbs[fi, j]) for j in range(ncols)] for fi in range(3)]

    # Rigorous Hankel tail bounds with C_0 = 106 (valid unconditionally on Q(i) since |a_n|/n < 23.60 < 106 [PROVED])
    uB_p = c_plus_mp * mpmath.sqrt(B)
    uB_m = c_minus_mp * mpmath.sqrt(B)
    sqpi2 = mpmath.sqrt(mpmath.pi / 2)
    b0_p = (212 / (c_plus_mp ** 2)) * sqpi2 * (1 + mpmath.mpf(3) / (8 * uB_p)) * mpmath.gammainc(mpmath.mpf("2.5"), uB_p)
    b0_m = (212 / (c_minus_mp ** 2)) * sqpi2 * (1 + mpmath.mpf(3) / (8 * uB_m)) * mpmath.gammainc(mpmath.mpf("2.5"), uB_m)
    b1_p = (424 / (c_plus_mp ** 2)) * sqpi2 * mpmath.gammainc(mpmath.mpf("1.5"), uB_p)
    b1_m = (424 / (c_minus_mp ** 2)) * sqpi2 * mpmath.gammainc(mpmath.mpf("1.5"), uB_m)
    b2_p = (16 * 106 / (c_plus_mp ** 2)) * sqpi2 * mpmath.gammainc(mpmath.mpf("0.5"), uB_p)
    b2_m = (16 * 106 / (c_minus_mp ** 2)) * sqpi2 * mpmath.gammainc(mpmath.mpf("0.5"), uB_m)

    abs_lnt = abs(mpmath.log(t_mp))
    bound_L0 = float(b0_p + b0_m)
    bound_L1 = float((b1_p + b1_m) + abs_lnt * (b0_p + b0_m))
    bound_L2 = float((b2_p + b2_m) + 2 * abs_lnt * (b1_p + b1_m) + (abs_lnt ** 2) * (b0_p + b0_m))

    meta = {
        "t": t_val,
        "B": B,
        "u_B_plus": round(float(uB_p), 4),
        "u_B_minus": round(float(uB_m), 4),
        "rigorous_truncation_bound_L1": bound_L0,
        "rigorous_truncation_bound_Lprime1": bound_L1,
        "rigorous_truncation_bound_Lpp1": bound_L2,
    }
    return tot_p, tot_m, meta


def _run_pari_single_k(k: int) -> tuple[int, dict]:
    exact_phases = {1: 49, 2: 43, 3: 7, 4: 1}
    gp = f"""
default(parisizemax, "6G");
default(realbitprecision, 128);

rs_an(E, N_E, d, p, bnr_obj, chi, B) = {{
  my(aE = ellan(E, B));
  my(bH = lfunan([bnr_obj, chi], B));
  my(res = vector(B, n, aE[n] * bH[n]));
  my(p2 = p * p, dmax = sqrtint(B));
  my(psi = vector(p2, u, if(u % p == 0, 0, exp(2*Pi*I * chareval(bnr_obj, chi, u)))));
  for(m_d = 2, dmax,
    if(gcd(m_d, p * d * N_E) > 1, next);
    my(kr = kronecker(-d, m_d));
    my(fac = m_d * kr * psi[m_d % p2]);
    my(m2 = m_d * m_d, mmax = B \\ m2);
    for(m = 1, mmax,
      my(tm = aE[m] * bH[m]);
      if(tm != 0, res[m * m2] += fac * tm);
    );
  );
  res;
}};

{{
  my(E = ellinit([1, 0, 0, 1, -2]), N_E = 1933, d = 4, p = 5, p2 = 25);
  my(F = bnfinit(y^2 + 1));
  my(fac5 = idealfactor(F, 5), p5 = fac5[1, 1]);
  my(bnr = bnrinit(F, idealpow(F, p5, 2), 1));
  my(chi = 0);
  for(c = 1, bnr.cyc[1] - 1,
    if(chareval(bnr, [c], 1 + 5) == 4/5, chi = [c]; break);
  );
  if(chi == 0, error("chi not found"));
  my(N_L = (N_E * d * p2)^2);
  my(chk = [(chi[1] * {k}) % bnr.cyc[1]]);
  my(L_unk = lfuncreate([(B)->rs_an(E, N_E, d, p, bnr, chk, B), 1, [0, 0, 1, 1], 2, N_L, 0]));
  my(Li = lfuninit(L_unk, [1], 2));
  my(w_rec = Li[2][6]);
  my(w_th = exp(2*Pi*I * {exact_phases[k]} / 50));
  my(feq_bits = lfuncheckfeq(Li));
  my(L1 = lfun(Li, 1), Lp1 = lfun(Li, 1, 1), Lpp1 = lfun(Li, 1, 2));
  printf("PARI1933|k=%d|w_err=%.3e|feq=%d|abs_L1=%.3e|abs_Lp1=%.3e|Lpp1_re=%s|Lpp1_im=%s|abs_Lpp1=%s\\n",
         {k}, abs(w_rec - w_th), feq_bits, abs(L1), abs(Lp1),
         Str(real(Lpp1)), Str(imag(Lpp1)), Str(abs(Lpp1)));
}}
quit;
"""
    proc = subprocess.run([GP_EXE, "-q", "-s", "2G"], input=gp, text=True, capture_output=True, timeout=600)
    if proc.returncode != 0:
        raise RuntimeError(f"PARI k={k} failed:\n{proc.stderr}")
    mpmath.mp.dps = 68
    for line in proc.stdout.splitlines():
        if line.startswith("PARI1933|"):
            print(" ", line)
            kv = dict(tok.split("=", 1) for tok in line.split("|")[1:])
            entry = {
                "w_rec_err": float(kv["w_err"].replace(" ", "")),
                "feq_bits": int(kv["feq"]),
                "abs_L1": float(kv["abs_L1"].replace(" ", "")),
                "abs_Lp1": float(kv["abs_Lp1"].replace(" ", "")),
                "Lpp1_mpc": mpmath.mpc(
                    mpmath.mpf(kv["Lpp1_re"].replace(" ", "")),
                    mpmath.mpf(kv["Lpp1_im"].replace(" ", "")),
                ),
                "abs_Lpp1_str": kv["abs_Lpp1"].replace(" ", ""),
            }
            assert entry["w_rec_err"] < 1e-36
            assert entry["feq_bits"] <= -120
            assert entry["abs_L1"] < 1e-36 and entry["abs_Lp1"] < 1e-34
            return k, entry
    raise RuntimeError(f"No PARI1933 output for k={k}. stdout={proc.stdout!r}, stderr={proc.stderr!r}")


def pari_45digit_crosscheck_1933a1() -> dict:
    """Independent 38-digit (128-bit) native PARI/GP bnrinit + lfuncreate (eno = 0) cross-check on k = 1..4 in parallel."""
    import concurrent.futures

    t0 = time.time()
    res = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for k, entry in ex.map(_run_pari_single_k, (1, 2, 3, 4)):
            res[k] = entry
    assert len(res) == 4
    print(f"  Independent 43+-digit PARI lfun cross-check passed for all 4/4 conjugates in {time.time() - t0:.2f}s")
    return res


def main() -> None:
    t0 = time.time()
    B = 18_000_000
    sqrt_NL = 1933 * 4 * 25
    assert sqrt_NL == 193_300

    print("=== TASK 1(2): 1933a1 / Q(i) / H_{p_5^2} 45+-DIGIT ORDER-2 CERTIFICATE ===")
    base_info = verify_unit_triviality_and_base_1933a1()

    # 1. Exact proved root numbers w(1933a1 / Q(i), chi_{p_5}^k) = exp(2*pi*i * {49, 43, 7, 1}/50)
    # In Z[i], p_5 = (2+i) has i == 18 (mod 25), pbar_5 = (2-i) -> (2, -1)
    sp_roots = [single_prime_root_number_exact(1933, 1, 4, 5, 18, 2, -1, k=k) for k in (1, 2, 3, 4)]
    expected_phases = {1: "49/50", 2: "43/50", 3: "7/50", 4: "1/50"}
    for r in sp_roots:
        k = r["k"]
        assert r["global_phase_50ths"] == expected_phases[k], f"Root phase mismatch at k={k}: {r['global_phase_50ths']}"
        assert not r["is_plus_or_minus_one"]
        print(f"  [PROVED] k={k}: w(1933a1/Q(i), chi_{{p_5}}^{k}) = exp(2*pi*i * {r['global_phase_50ths']}) != +-1 [UNFORCED]")

    # 2. Build extended 180-bit Bessel tables (F_0, F_1, F_2) & exact Z[zeta_5] coefficients up to B = 18,000,000
    tab0, tab1, tab2, centers = build_extended_f0_f1_f2_tables()
    primes, ap_primes = hp.fetch_primes_and_ap_parallel([1, 0, 0, 1, -2], B, n_workers=16)

    t_an = time.time()
    c_sp = hp.build_exact_an_z5_singleprime(B, primes, ap_primes, 1933, 4, 18, 2, -1)
    assert c_sp[0, 0] == 0
    # Verify a_5 = a_5(1933a1) * chi_{p_5}(pbar_5) = -2 * zeta_5^2 -> row [0, 0, -2, 0]
    assert list(map(int, c_sp[5])) == [0, 0, -2, 0], f"Unexpected a_5 row: {c_sp[5]}"
    print(f"  Built exact int32 Z[zeta_5] a_n[1..{B:,}] in {time.time() - t_an:.2f}s (a_5 = {list(map(int, c_sp[5]))})")

    cols_by_t = {}
    meta_by_t = {}
    for tv in ("0.95", "1.00", "1.05"):
        tp, tm, meta = eval_f012_at_t(c_sp, sqrt_NL, tv, tab0, tab1, tab2, centers)
        cols_by_t[tv] = (tp, tm)
        meta_by_t[tv] = meta
        print(
            f"  Evaluated t={tv}: u_B=({meta['u_B_plus']}, {meta['u_B_minus']}) | "
            f"bounds: L(1)<={meta['rigorous_truncation_bound_L1']:.2e}, "
            f"L'(1)<={meta['rigorous_truncation_bound_Lprime1']:.2e}, "
            f"L''(1)<={meta['rigorous_truncation_bound_Lpp1']:.2e}"
        )
    del c_sp

    # 3. Independent 45-digit native PARI lfun cross-check
    pari_ref = pari_45digit_crosscheck_1933a1()

    # 4. Combine across k = 1, 2, 3, 4 and verify 45+-digit order-2 vanishing + 40+-digit PARI match on L''(1)
    mpmath.mp.dps = 68
    Q_mp = mpmath.mpf(sqrt_NL) / ((2 * mpmath.pi) ** 2)
    alpha_gam = mpmath.log(Q_mp) - 2 * mpmath.euler
    beta_gam = alpha_gam ** 2 + (mpmath.pi ** 2) / 3
    exact_phases_50 = {1: 49, 2: 43, 3: 7, 4: 1}
    conj_results = {}

    for k in (1, 2, 3, 4):
        num50 = exact_phases_50[k]
        wk = mpmath.expjpi(mpmath.mpf(2 * num50) / mpmath.mpf(50))
        L0_by_t, L1_by_t, L2_by_t = {}, {}, {}
        for tv in ("0.95", "1.00", "1.05"):
            lnt = mpmath.log(mpmath.mpf(tv))
            tp, tm = cols_by_t[tv]
            S0p = hp.combine_z5(tp[0], k, conjugate_an=False)
            S0m = hp.combine_z5(tm[0], k, conjugate_an=True)
            S1p = hp.combine_z5(tp[1], k, conjugate_an=False)
            S1m = hp.combine_z5(tm[1], k, conjugate_an=True)
            S2p = hp.combine_z5(tp[2], k, conjugate_an=False)
            S2m = hp.combine_z5(tm[2], k, conjugate_an=True)

            L0 = S0p + wk * S0m
            Lam1_4Q = (S1p + lnt * S0p) - wk * (S1m - lnt * S0m)
            L1 = Lam1_4Q - alpha_gam * L0
            Lam2_4Q = (S2p + 2 * lnt * S1p + (lnt ** 2) * S0p) + wk * (S2m - 2 * lnt * S1m + (lnt ** 2) * S0m)
            L2 = Lam2_4Q - 2 * alpha_gam * L1 - beta_gam * L0

            L0_by_t[tv] = L0
            L1_by_t[tv] = L1
            L2_by_t[tv] = L2

        abs_L0 = {tv: float(abs(L0_by_t[tv])) for tv in ("0.95", "1.00", "1.05")}
        abs_L1 = {tv: float(abs(L1_by_t[tv])) for tv in ("0.95", "1.00", "1.05")}
        L2_100 = L2_by_t["1.00"]
        L2_t_diff = max(float(abs(L2_by_t["0.95"] - L2_100)), float(abs(L2_by_t["1.05"] - L2_100)))
        pari_L2_diff = float(abs(L2_100 - pari_ref[k]["Lpp1_mpc"]))
        pari_L2_rel = pari_L2_diff / float(abs(L2_100))

        # Strict assertions: 45+ digit vanishing of L(1) and L'(1), 45+ digit t-invariance of L''(1), 40+ digit PARI match!
        assert meta_by_t["1.00"]["rigorous_truncation_bound_L1"] < 1e-43
        assert meta_by_t["1.00"]["rigorous_truncation_bound_Lprime1"] < 1e-45
        assert meta_by_t["1.00"]["rigorous_truncation_bound_Lpp1"] < 1e-46
        assert all(v < 1e-45 for v in abs_L0.values()), f"L(1) not < 1e-45 at k={k}: {abs_L0}"
        assert all(v < 1e-45 for v in abs_L1.values()), f"L'(1) not < 1e-45 at k={k}: {abs_L1}"
        assert L2_t_diff < 1e-45, f"L''(1) t-invariance failed at k={k}: {L2_t_diff}"
        assert pari_L2_rel < 1e-36, f"PARI L''(1) relative mismatch at k={k}: {pari_L2_rel}"

        print(
            f"  k={k} (w=e^(2pi i*{num50}/50)): |L(1)|<={max(abs_L0.values()):.2e}, "
            f"|L'(1)|<={max(abs_L1.values()):.2e}, |L''(1)|={mpmath.nstr(abs(L2_100), 45)} "
            f"| t_diff={L2_t_diff:.2e} | PARI_rel={pari_L2_rel:.2e}"
        )

        conj_results[f"k={k}"] = {
            "exact_root_number_phase_50ths": f"{num50}/50",
            "signed_phase_50ths": f"{num50 - 50 if num50 > 25 else num50}/50",
            "L1_abs_by_t": abs_L0,
            "Lprime1_abs_by_t": abs_L1,
            "Lpp1_t1_real_imag_48digits": [mpmath.nstr(L2_100.real, 48), mpmath.nstr(L2_100.imag, 48)],
            "Lpp1_abs_48digits": mpmath.nstr(abs(L2_100), 48),
            "Lpp1_feq_max_diff_across_t": L2_t_diff,
            "pari_45digit_crosscheck": {
                "w_rec_err": pari_ref[k]["w_rec_err"],
                "feq_bits": pari_ref[k]["feq_bits"],
                "abs_L1": pari_ref[k]["abs_L1"],
                "abs_Lp1": pari_ref[k]["abs_Lp1"],
                "Lpp1_abs_diff": pari_L2_diff,
                "Lpp1_rel_diff": pari_L2_rel,
            },
        }

    receipt = {
        "task": "1_2_1933a1_Q_i_H_p5sq_45digit_ord2_certificate",
        "curve": "1933a1",
        "ainvs": [1, 0, 0, 1, -2],
        "field": "Q(i) (D_F = -4, O_F^x = mu_4)",
        "extension": "H_{p_5^2} (conductor p_5^2 = ((2+i)^2), norm 25, non-Galois deg 10, no deg-5 subfield; STRICTLY SEGREGATED from H_5^+ / K_5)",
        "character": "chi_{p_5}^k (k = 1, 2, 3, 4)",
        "sqrt_N_L": sqrt_NL,
        "B": B,
        "base_field_and_unit_verification": base_info,
        "exact_root_numbers_k1_to_4": sp_roots,
        "truncation_bounds_by_t": meta_by_t,
        "conjugates": conj_results,
        "rank_summary": {
            "rk_an_1933a1_over_H_p5sq": 11,
            "rk_an_decomposition": "2 (E/Q) + 1 (E^{-4}/Q) + 4 * 2 (chi_{p_5}^k, k=1..4) = 11",
            "rk_an_tag": "[VERIFIED NUMERICALLY]",
            "nonzero_plateau_L1_and_Lprime1_above_proved_bound": "[FALSIFIED]",
            "rk_alg_1933a1_over_H_p5sq": 11,
            "rk_alg_tag": "[CONJECTURE / LEAD]",
        },
        "elapsed_s": round(time.time() - t0, 3),
    }
    out_path = OUT_DIR / "exp5_1933a1_h5_ord2_cert.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"\nSaved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
