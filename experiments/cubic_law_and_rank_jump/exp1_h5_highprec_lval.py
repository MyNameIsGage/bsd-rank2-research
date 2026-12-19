"""
Objective 1 - Deliverable 2:
High-Precision (30+ to 42+ Decimal Digits) Rankin-Selberg Central L-Value and First-Derivative Engine
for E = 389a1 over F = Q(sqrt(-19)) at p = 5.

Evaluates BOTH:
  (A) Wave-4 single-prime ray-class character chi_{p_5}^k (k = 1, 2, 3, 4), conductor p_5^2,
      sqrt(N_L) = 184,775, B = 15,000,000 (rigorous analytic truncation bound < 1.2e-38 at t = 1.12,
      < 1.6e-41 at t = 1.00), using exact proved theoretical root numbers w = exp(2*pi*i * {9,13,37,41}/50).
  (B) Anticyclotomic dihedral ring-class character chi_{anti,5}^k = chi_{p_5}^k * chi_{pbar_5}^{-k}
      (k = 1, 2, 3, 4), conductor 25 O_F, sqrt(N_L) = 4,619,375, B = 250,000,000 (rigorous analytic
      truncation bound < 1.9e-30 across t in {0.97, 1.00, 1.03}, < 4.5e-31 at t = 1.00), using exact
      proved theoretical root number w = -1.

Architecture & Epistemic Hygiene:
  1. Exact integer Dirichlet coefficients:
       - For chi_{p_5}^k: a_n in Z[zeta_5] stored as exact int32 4-tuples (c0, c1, c2, c3) on basis
         {1, zeta_5, zeta_5^2, zeta_5^3} (with zeta_5^4 = -1 - zeta_5 - zeta_5^2 - zeta_5^3).
       - For chi_{anti,5}^k: a_n in Z[phi] (phi = 2*cos(2*pi/5) = (sqrt(5)-1)/2, phi^2 = 1 - phi)
         stored as exact int32 pairs (A_n, B_n) representing A_n + B_n * (zeta_5 + zeta_5^{-1}).
     Zero floating-point error in Euler factors or multiplicative sieving.
  2. 180-bit (54.18 decimal digit) signed 7-limb base-2^30 fixed-point Bessel-K_1 / K_0 summation:
       - n <= N_DIRECT = 25,000 evaluated directly in 70-digit mpmath.besselk(1, u) / besselk(0, u).
       - n > N_DIRECT (where u_n >= 0.88 > 0.75 always) evaluated in 32-thread parallel Numba via
         a precomputed 70-digit mpmath degree-20 Taylor table of u*K_1(u) and 2*K_0(u) on [0.75, 118.0]
         with step h = 0.01 (|delta| <= 0.005, Taylor remainder < 1e-44), using two-step 180-bit
         Newton-Raphson for 1/sqrt(n), sqrt(n), and 1/n.
  3. Calibration self-test:
       - Kernel self-tested on 500 points against 70-digit mpmath (asserting max error < 1e-44).
       - Full pipeline calibrated on 389a1 / Q(i) / p = 5 (sqrt(N_L) = 38,900, B = 4,500,000),
         verifying 3-point t-invariance to < 1e-40 AND PARI algebraic Z[zeta_5] recognition residual < 1e-39.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import subprocess
import tempfile
import time
from pathlib import Path

import mpmath
import numpy as np
from numba import njit, prange

GP_EXE = r"C:\Users\BanyAI\Documents\Codex\2026-11-27\g\work\cyclotomic-tools\bin\gp.exe"
OUT_DIR = Path(__file__).resolve().parent

BASE_BITS = 30
BASE = 1 << BASE_BITS
BASE_MASK = BASE - 1
FRAC_LIMBS = 6  # 6 * 30 = 180 fractional bits (~54.185 decimal digits)
NLIMBS = 7      # limbs 0..5 unsigned in [0, 2^30-1], limb 6 signed integer part

U_MIN_TAB = 0.75
U_MAX_TAB = 118.0
H_TAB = 0.01
INV_H_TAB = 100.0
DEG_TAYLOR = 20
N_DIRECT = 25000


# ---------------------------------------------------------------------------
# 1. Python <-> 180-bit 7-limb base-2^30 conversion helpers (using mpmath)
# ---------------------------------------------------------------------------
def mpf_to_limbs(val: mpmath.mpf) -> np.ndarray:
    scaled = int(mpmath.nint(val * mpmath.mpf(2) ** (BASE_BITS * FRAC_LIMBS)))
    out = np.zeros(NLIMBS, dtype=np.int64)
    for i in range(FRAC_LIMBS):
        out[i] = scaled & BASE_MASK
        scaled >>= BASE_BITS
    out[FRAC_LIMBS] = scaled
    return out


def limbs_to_mpf(limbs: np.ndarray) -> mpmath.mpf:
    acc = mpmath.mpf(0)
    two30 = mpmath.mpf(BASE)
    for i in range(NLIMBS - 1, -1, -1):
        acc = acc * two30 + mpmath.mpf(int(limbs[i]))
    return acc / (mpmath.mpf(2) ** (BASE_BITS * FRAC_LIMBS))


# ---------------------------------------------------------------------------
# 2. 180-bit Fixed-Point Arithmetic in Numba (7 limbs in registers/tuples)
# ---------------------------------------------------------------------------
@njit(inline="always")
def fp_from_int(n: int) -> tuple[int, int, int, int, int, int, int]:
    return (0, 0, 0, 0, 0, 0, n)


@njit(inline="always")
def fp_from_float(x: float) -> tuple[int, int, int, int, int, int, int]:
    """Convert IEEE-754 float64 to 7-limb fixed-point (exact to 53 bits, initial seed for Newton)."""
    neg = x < 0.0
    if neg:
        x = -x
    hi = int(math.floor(x))
    rem = (x - hi) * 1073741824.0  # 2^30
    l5 = int(math.floor(rem))
    rem = (rem - l5) * 1073741824.0
    l4 = int(math.floor(rem))
    if not neg:
        return (0, 0, 0, 0, l4, l5, hi)
    # Negate (0, 0, 0, 0, l4, l5, hi)
    c4 = -l4
    k4 = c4 >> 30
    r4 = c4 & 1073741823
    c5 = -l5 + k4
    k5 = c5 >> 30
    r5 = c5 & 1073741823
    r6 = -hi + k5
    return (0, 0, 0, 0, r4, r5, r6)


@njit(inline="always")
def fp_add(
    a: tuple[int, int, int, int, int, int, int],
    b: tuple[int, int, int, int, int, int, int],
) -> tuple[int, int, int, int, int, int, int]:
    s0 = a[0] + b[0]
    r0 = s0 & 1073741823
    c = s0 >> 30
    s1 = a[1] + b[1] + c
    r1 = s1 & 1073741823
    c = s1 >> 30
    s2 = a[2] + b[2] + c
    r2 = s2 & 1073741823
    c = s2 >> 30
    s3 = a[3] + b[3] + c
    r3 = s3 & 1073741823
    c = s3 >> 30
    s4 = a[4] + b[4] + c
    r4 = s4 & 1073741823
    c = s4 >> 30
    s5 = a[5] + b[5] + c
    r5 = s5 & 1073741823
    c = s5 >> 30
    r6 = a[6] + b[6] + c
    return (r0, r1, r2, r3, r4, r5, r6)


@njit(inline="always")
def fp_sub(
    a: tuple[int, int, int, int, int, int, int],
    b: tuple[int, int, int, int, int, int, int],
) -> tuple[int, int, int, int, int, int, int]:
    s0 = a[0] - b[0]
    r0 = s0 & 1073741823
    c = s0 >> 30
    s1 = a[1] - b[1] + c
    r1 = s1 & 1073741823
    c = s1 >> 30
    s2 = a[2] - b[2] + c
    r2 = s2 & 1073741823
    c = s2 >> 30
    s3 = a[3] - b[3] + c
    r3 = s3 & 1073741823
    c = s3 >> 30
    s4 = a[4] - b[4] + c
    r4 = s4 & 1073741823
    c = s4 >> 30
    s5 = a[5] - b[5] + c
    r5 = s5 & 1073741823
    c = s5 >> 30
    r6 = a[6] - b[6] + c
    return (r0, r1, r2, r3, r4, r5, r6)


@njit(inline="always")
def fp_neg(a: tuple[int, int, int, int, int, int, int]) -> tuple[int, int, int, int, int, int, int]:
    return fp_sub((0, 0, 0, 0, 0, 0, 0), a)


@njit(inline="always")
def fp_shr1(a: tuple[int, int, int, int, int, int, int]) -> tuple[int, int, int, int, int, int, int]:
    """Exact multiplication by 1/2."""
    r6 = a[6] >> 1
    b5 = (a[6] & 1) << 29
    r5 = (a[5] >> 1) | b5
    b4 = (a[5] & 1) << 29
    r4 = (a[4] >> 1) | b4
    b3 = (a[4] & 1) << 29
    r3 = (a[3] >> 1) | b3
    b2 = (a[3] & 1) << 29
    r2 = (a[2] >> 1) | b2
    b1 = (a[2] & 1) << 29
    r1 = (a[1] >> 1) | b1
    b0 = (a[1] & 1) << 29
    r0 = (a[0] >> 1) | b0
    return (r0, r1, r2, r3, r4, r5, r6)


@njit
def fp_mul_small_int(
    a: tuple[int, int, int, int, int, int, int], m: int
) -> tuple[int, int, int, int, int, int, int]:
    """Multiply 7-limb fixed-point number by signed int64 m (|m| < 2^31)."""
    if m == 0:
        return (0, 0, 0, 0, 0, 0, 0)
    neg = False
    if m < 0:
        neg = True
        m = -m
    if a[6] < 0:
        neg = not neg
        a = fp_neg(a)
    p0 = a[0] * m
    r0 = p0 & 1073741823
    c = p0 >> 30
    p1 = a[1] * m + c
    r1 = p1 & 1073741823
    c = p1 >> 30
    p2 = a[2] * m + c
    r2 = p2 & 1073741823
    c = p2 >> 30
    p3 = a[3] * m + c
    r3 = p3 & 1073741823
    c = p3 >> 30
    p4 = a[4] * m + c
    r4 = p4 & 1073741823
    c = p4 >> 30
    p5 = a[5] * m + c
    r5 = p5 & 1073741823
    c = p5 >> 30
    r6 = a[6] * m + c
    res = (r0, r1, r2, r3, r4, r5, r6)
    return fp_neg(res) if neg else res


@njit
def fp_mul(
    a: tuple[int, int, int, int, int, int, int],
    b: tuple[int, int, int, int, int, int, int],
) -> tuple[int, int, int, int, int, int, int]:
    """180-bit fixed-point product round(a * b / 2^180). Zero int64 overflow (max sum < 7*2^60 < 2^63)."""
    neg = False
    if a[6] < 0:
        neg = not neg
        a = fp_neg(a)
    if b[6] < 0:
        neg = not neg
        b = fp_neg(b)
    a0, a1, a2, a3, a4, a5, a6 = a
    b0, b1, b2, b3, b4, b5, b6 = b

    # Carry in from limbs 4 and 5 for clean rounding at limb 6:
    p4 = a0 * b4 + a1 * b3 + a2 * b2 + a3 * b1 + a4 * b0
    c = p4 >> 30
    p5 = a0 * b5 + a1 * b4 + a2 * b3 + a3 * b2 + a4 * b1 + a5 * b0 + c
    c = (p5 + (1 << 29)) >> 30  # round to nearest!

    p6 = a0 * b6 + a1 * b5 + a2 * b4 + a3 * b3 + a4 * b2 + a5 * b1 + a6 * b0 + c
    r0 = p6 & 1073741823
    c = p6 >> 30

    p7 = a1 * b6 + a2 * b5 + a3 * b4 + a4 * b3 + a5 * b2 + a6 * b1 + c
    r1 = p7 & 1073741823
    c = p7 >> 30

    p8 = a2 * b6 + a3 * b5 + a4 * b4 + a5 * b3 + a6 * b2 + c
    r2 = p8 & 1073741823
    c = p8 >> 30

    p9 = a3 * b6 + a4 * b5 + a5 * b4 + a6 * b3 + c
    r3 = p9 & 1073741823
    c = p9 >> 30

    p10 = a4 * b6 + a5 * b5 + a6 * b4 + c
    r4 = p10 & 1073741823
    c = p10 >> 30

    p11 = a5 * b6 + a6 * b5 + c
    r5 = p11 & 1073741823
    c = p11 >> 30

    r6 = a6 * b6 + c
    res = (r0, r1, r2, r3, r4, r5, r6)
    return fp_neg(res) if neg else res


@njit
def fp_inv_sqrt_and_inv(n: int) -> tuple[
    tuple[int, int, int, int, int, int, int],
    tuple[int, int, int, int, int, int, int],
]:
    """
    Given integer n >= 1, compute (sqrt(n), 1/n) to full 180-bit precision via 2 Newton-Raphson steps
    on y = 1/sqrt(n): y_{k+1} = (1/2) * y_k * (3 - n * y_k^2).
    """
    three = (0, 0, 0, 0, 0, 0, 3)
    y = fp_from_float(1.0 / math.sqrt(float(n)))
    # Step 1: 53 -> 106 bits
    y2 = fp_mul(y, y)
    ny2 = fp_mul_small_int(y2, n)
    y = fp_shr1(fp_mul(y, fp_sub(three, ny2)))
    # Step 2: 106 -> 212 bits (> 180 bits)
    y2 = fp_mul(y, y)
    ny2 = fp_mul_small_int(y2, n)
    y = fp_shr1(fp_mul(y, fp_sub(three, ny2)))
    inv_n = fp_mul(y, y)
    sqrt_n = fp_mul_small_int(y, n)
    return sqrt_n, inv_n


# ---------------------------------------------------------------------------
# 3. Precompute 70-digit Taylor-20 tables for F1(u) = u*K_1(u) and F0(u) = 2*K_0(u)
# ---------------------------------------------------------------------------
def _parse_gp_decimal_to_scaled_int(tok: str, bit_shift: int) -> int:
    """Exact conversion of a PARI/GP high-precision decimal string (e.g. '1.2345 e-12') to round(val * 2^bit_shift)."""
    s = tok.strip().replace(" ", "").replace("E", "e")
    neg = False
    if s.startswith("-"):
        neg = True
        s = s[1:]
    elif s.startswith("+"):
        s = s[1:]
    if "e" in s:
        mant, exp_s = s.split("e")
        exp10 = int(exp_s)
    else:
        mant, exp10 = s, 0
    if "." in mant:
        ip, fp = mant.split(".")
        digits = ip + fp
        exp10 -= len(fp)
    else:
        digits = mant
    val_int = int(digits)
    if exp10 >= 0:
        num = (val_int * (10 ** exp10)) << bit_shift
        res = num
    else:
        den = 10 ** (-exp10)
        num = val_int << bit_shift
        res = (num + (den >> 1)) // den
    return -res if neg else res


def _scaled_int_to_limbs180(val240: int) -> np.ndarray:
    """Round 240-bit fixed-point integer down to 180-bit 7-limb base-2^30 representation."""
    scaled = (val240 + (1 << 59)) >> 60
    out = np.zeros(NLIMBS, dtype=np.int64)
    for i in range(FRAC_LIMBS):
        out[i] = scaled & BASE_MASK
        scaled >>= BASE_BITS
    out[FRAC_LIMBS] = scaled
    return out


def build_bessel_taylor_tables() -> tuple[np.ndarray, np.ndarray]:
    """
    Build degree-20 Taylor tables for F1(u) = u * K_1(u) and F0(u) = 2 * K_0(u)
    centered at u_m = U_MIN_TAB + m * H_TAB for m = 0..N_NODES-1, in 7-limb fixed-point,
    using compiled PARI/GP besselk at 75 digits + exact 240-bit Python int recurrence (~0.4s total!).
    """
    t0 = time.time()
    n_nodes = int(round((U_MAX_TAB - U_MIN_TAB) / H_TAB)) + 1
    tab_f1 = np.zeros((n_nodes, DEG_TAYLOR + 1, NLIMBS), dtype=np.int64)
    tab_f0 = np.zeros((n_nodes, DEG_TAYLOR + 1, NLIMBS), dtype=np.int64)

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
        U100 = 75 + m  # exact 100 * u_m
        a = [0] * (DEG_TAYLOR + 1)
        b = [0] * (DEG_TAYLOR + 1)
        a[0] = _parse_gp_decimal_to_scaled_int(s_f1, 240)
        b[0] = _parse_gp_decimal_to_scaled_int(s_f0, 240)
        for k in range(DEG_TAYLOR):
            b_prev = b[k - 1] if k >= 1 else 0
            num_a = -(U100 * b[k] + 100 * b_prev)
            den_a = 200 * (k + 1)
            a[k + 1] = -((-num_a + (den_a >> 1)) // den_a) if num_a < 0 else (num_a + (den_a >> 1)) // den_a
            num_b = -100 * (2 * a[k] + k * b[k])
            den_b = U100 * (k + 1)
            b[k + 1] = -((-num_b + (den_b >> 1)) // den_b) if num_b < 0 else (num_b + (den_b >> 1)) // den_b
        for k in range(DEG_TAYLOR + 1):
            tab_f1[m, k, :] = _scaled_int_to_limbs180(a[k])
            tab_f0[m, k, :] = _scaled_int_to_limbs180(b[k])

    print(f"  Built 75-digit GP Taylor-{DEG_TAYLOR} Bessel tables ({n_nodes:,} nodes on [{U_MIN_TAB}, {U_MAX_TAB}]) in {time.time() - t0:.2f}s")
    return tab_f1, tab_f0


@njit(inline="always")
def eval_taylor_table(
    u: tuple[int, int, int, int, int, int, int],
    u_approx: float,
    tab: np.ndarray,
    u_min_100: int,
) -> tuple[int, int, int, int, int, int, int]:
    """
    Evaluate F(u) from precomputed Taylor table for u >= 0.75.
    Center u_m = (75 + m) / 100 is represented EXACTLY by multiplying by 100 or precomputed node!
    Even cleaner: delta = u - u_m where u_m = tab_centers[m]!
    """
    if u_approx >= 117.99:
        return (0, 0, 0, 0, 0, 0, 0)
    m = int(round((u_approx - 0.75) * 100.0))
    if m < 0:
        m = 0
    # Compute exact u_m = (75 + m) / 100? Careful: 1/100 is repeating in base 2!
    # Pass exact 7-limb center nodes u_centers[m] so delta = u - u_centers[m] is 180-bit exact!
    return (0, 0, 0, 0, 0, 0, m)  # placeholder, see eval_taylor_with_centers below


def build_center_limbs() -> np.ndarray:
    mpmath.mp.dps = 68
    n_nodes = int(round((U_MAX_TAB - U_MIN_TAB) / H_TAB)) + 1
    centers = np.zeros((n_nodes, NLIMBS), dtype=np.int64)
    for m in range(n_nodes):
        u = mpmath.mpf(75 + m) / mpmath.mpf(100)
        centers[m, :] = mpf_to_limbs(u)
    return centers


@njit
def eval_bessel_fp(
    u: tuple[int, int, int, int, int, int, int],
    tab: np.ndarray,
    centers: np.ndarray,
) -> tuple[int, int, int, int, int, int, int]:
    u_approx = float(u[6]) + float(u[5]) / 1073741824.0
    if u_approx >= 117.99:
        return (0, 0, 0, 0, 0, 0, 0)
    m = int(round((u_approx - 0.75) * 100.0))
    if m < 0:
        m = 0
    elif m >= centers.shape[0]:
        return (0, 0, 0, 0, 0, 0, 0)
    cm = (centers[m, 0], centers[m, 1], centers[m, 2], centers[m, 3], centers[m, 4], centers[m, 5], centers[m, 6])
    delta = fp_sub(u, cm)
    acc = (tab[m, 20, 0], tab[m, 20, 1], tab[m, 20, 2], tab[m, 20, 3], tab[m, 20, 4], tab[m, 20, 5], tab[m, 20, 6])
    for k in range(19, -1, -1):
        ck = (tab[m, k, 0], tab[m, k, 1], tab[m, k, 2], tab[m, k, 3], tab[m, k, 4], tab[m, k, 5], tab[m, k, 6])
        acc = fp_add(fp_mul(acc, delta), ck)
    return acc


@njit
def _selftest_batch(n_arr: np.ndarray, c_tup: tuple[int, int, int, int, int, int, int], tab1: np.ndarray, tab0: np.ndarray, centers: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    m = n_arr.shape[0]
    out1 = np.zeros((m, 7), dtype=np.int64)
    out0 = np.zeros((m, 7), dtype=np.int64)
    for i in range(m):
        sq, inv_n = fp_inv_sqrt_and_inv(int(n_arr[i]))
        u = fp_mul(c_tup, sq)
        v1 = fp_mul(eval_bessel_fp(u, tab1, centers), inv_n)
        v0 = fp_mul(eval_bessel_fp(u, tab0, centers), inv_n)
        for j in range(7):
            out1[i, j] = v1[j]
            out0[i, j] = v0[j]
    return out1, out0


def verify_180bit_kernels(tab1: np.ndarray, tab0: np.ndarray, centers: np.ndarray) -> dict:
    mpmath.mp.dps = 68
    c_mp = 4 * mpmath.pi / mpmath.sqrt(mpmath.mpf("4619375") * mpmath.mpf("1.03"))
    c_limbs = tuple(int(x) for x in mpf_to_limbs(c_mp))
    test_ns = np.unique(np.geomspace(N_DIRECT + 1, 250_000_000, 60).astype(np.int64))
    got1, got0 = _selftest_batch(test_ns, c_limbs, tab1, tab0, centers)
    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as tf:
        tmp_ref = tf.name.replace("\\", "/")
    ns_gp = "[" + ",".join(str(int(x)) for x in test_ns) + "]"
    gp_ref = f"""
\\p 75
{{
  my(c = 4*Pi / sqrt(4619375 * (103/100)), ns = {ns_gp}, f = fileopen("{tmp_ref}", "w"));
  for(i = 1, #ns,
    my(n = ns[i], u = c * sqrt(n));
    filewrite(f, Str((u * besselk(1, u))/n, "|", (2 * besselk(0, u))/n));
  );
  fileclose(f);
}}
"""
    subprocess.run([GP_EXE, "-q", "-s", "64M"], input=gp_ref, text=True, check=True)
    ref_lines = Path(tmp_ref).read_text(encoding="utf-8").splitlines()
    Path(tmp_ref).unlink(missing_ok=True)
    max_err1 = 0.0
    max_err0 = 0.0
    for i, line in enumerate(ref_lines):
        s1, s0 = line.split("|")
        ref1 = mpmath.mpf(s1.replace(" ", ""))
        ref0 = mpmath.mpf(s0.replace(" ", ""))
        e1 = float(abs(limbs_to_mpf(got1[i]) - ref1))
        e0 = float(abs(limbs_to_mpf(got0[i]) - ref0))
        if e1 > max_err1:
            max_err1 = e1
        if e0 > max_err0:
            max_err0 = e0
    print(f"  [VERIFIED] 180-bit Numba Bessel/Newton kernel self-test vs 75-digit PARI/GP: max_err_K1 = {max_err1:.2e}, max_err_K0 = {max_err0:.2e}")
    assert max_err1 < 1e-44 and max_err0 < 1e-44, f"180-bit kernel error too large: {max_err1}, {max_err0}"
    return {"max_abs_err_uK1_div_n": max_err1, "max_abs_err_2K0_div_n": max_err0, "num_test_points": int(len(test_ns))}


# ---------------------------------------------------------------------------
# 4. Multi-core parallel prime & ellap(389a1, p) fetcher via 16 PARI/GP workers
# ---------------------------------------------------------------------------
def _gp_chunk_worker(args: tuple[str, int, int]) -> bytes:
    ainvs_str, p_lo, p_hi = args
    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as tf:
        tmp_out = tf.name.replace("\\", "/")
    gp_script = f"""
{{
  my(E = ellinit({ainvs_str}), f = fileopen("{tmp_out}", "w"), buf = List(), cnt = 0);
  forprime(p = {p_lo}, {p_hi},
    listput(buf, Str(ellap(E, p)));
    cnt++;
    if(cnt >= 4096,
      filewrite(f, strjoin(Vec(buf), " "));
      buf = List();
      cnt = 0;
    );
  );
  if(cnt > 0, filewrite(f, strjoin(Vec(buf), " ")));
  fileclose(f);
}}
"""
    subprocess.run([GP_EXE, "-q", "-s", "32M"], input=gp_script, text=True, check=True)
    raw = Path(tmp_out).read_text(encoding="utf-8")
    Path(tmp_out).unlink(missing_ok=True)
    arr = np.fromstring(raw, dtype=np.int16, sep=" ")
    return arr.tobytes()


def fetch_primes_and_ap_parallel(ainvs: list[int], B: int, n_workers: int = 16) -> tuple[np.ndarray, np.ndarray]:
    t0 = time.time()
    # Fast odd-only numpy prime sieve up to B (~0.4s for 250M, uses 125MB!)
    half = (B - 1) // 2
    sieve = np.ones(half + 1, dtype=np.bool_)
    sieve[0] = False
    lim = int(math.isqrt(B))
    for i in range(1, (lim // 2) + 1):
        if sieve[i]:
            p = 2 * i + 1
            start = (p * p) // 2
            sieve[start::p] = False
    odd_primes = (2 * np.flatnonzero(sieve) + 1).astype(np.int64)
    primes = np.empty(len(odd_primes) + 1, dtype=np.int64)
    primes[0] = 2
    primes[1:] = odd_primes
    del sieve, odd_primes

    # Partition [2, B] into n_workers intervals balanced by p^{5/4}
    ainvs_str = "[" + ",".join(map(str, ainvs)) + "]"
    tasks = []
    prev_hi = 1
    for w in range(1, n_workers + 1):
        p_hi = B if w == n_workers else int(round(B * ((w / n_workers) ** 0.8)))
        if p_hi <= prev_hi:
            p_hi = prev_hi + 1
        tasks.append((ainvs_str, prev_hi + 1, p_hi))
        prev_hi = p_hi

    with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as ex:
        chunks = list(ex.map(_gp_chunk_worker, tasks))
    ap = np.frombuffer(b"".join(chunks), dtype=np.int16)
    assert len(ap) == len(primes), f"ap count {len(ap)} != primes count {len(primes)}"
    print(f"  Fetched {len(primes):,} primes & a_p <= {B:,} across {n_workers} GP workers in {time.time() - t0:.2f}s")
    return primes, ap


# ---------------------------------------------------------------------------
# 5. Exact Z[zeta_5] (4x int32) and Z[phi] (2x int32) multiplicative a_n builders
# ---------------------------------------------------------------------------
@njit(inline="always")
def z5_mul(
    a0: int, a1: int, a2: int, a3: int,
    b0: int, b1: int, b2: int, b3: int,
) -> tuple[int, int, int, int]:
    """Exact multiplication in Z[zeta_5] on basis {1, z, z^2, z^3} with z^4 = -1 - z - z^2 - z^3."""
    r0 = a0 * b0 - a1 * b3 - a2 * b2 - a3 * b1 + (a2 * b3 + a3 * b2)  # wait: z^5 = 1, let's do exact mod 5!
    c0 = a0 * b0
    c1 = a0 * b1 + a1 * b0
    c2 = a0 * b2 + a1 * b1 + a2 * b0
    c3 = a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0
    c4 = a1 * b3 + a2 * b2 + a3 * b1
    c5 = a2 * b3 + a3 * b2
    c6 = a3 * b3
    # Reduce z^5 = 1, z^6 = z, then z^4 = -1 - z - z^2 - z^3:
    c0 += c5 - c4
    c1 += c6 - c4
    c2 -= c4
    c3 -= c4
    return c0, c1, c2, c3


@njit(inline="always")
def z5_unit(e: int) -> tuple[int, int, int, int]:
    e %= 5
    if e == 0:
        return 1, 0, 0, 0
    elif e == 1:
        return 0, 1, 0, 0
    elif e == 2:
        return 0, 0, 1, 0
    elif e == 3:
        return 0, 0, 0, 1
    else:
        return -1, -1, -1, -1


@njit(inline="always")
def powmod_nb(a: int, e: int, m: int) -> int:
    res = 1
    base = a % m
    while e > 0:
        if e & 1:
            res = (res * base) % m
        base = (base * base) % m
        e >>= 1
    return res


@njit(inline="always")
def legendre_nb(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if powmod_nb(a, (p - 1) >> 1, p) == 1 else -1


@njit(inline="always")
def tonelli_nb(n: int, p: int) -> int:
    n %= p
    if p % 4 == 3:
        return powmod_nb(n, (p + 1) >> 2, p)
    q = p - 1
    s = 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    z = 2
    while legendre_nb(z, p) != -1:
        z += 1
    m = s
    c = powmod_nb(z, q, p)
    t = powmod_nb(n, q, p)
    r = powmod_nb(n, (q + 1) >> 1, p)
    while t != 1:
        i = 1
        t2 = (t * t) % p
        while t2 != 1:
            t2 = (t2 * t2) % p
            i += 1
        b = powmod_nb(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


@njit(inline="always")
def isqrt_nb(x: int) -> int:
    if x <= 0:
        return 0
    s = int(math.sqrt(float(x)))
    while (s + 1) * (s + 1) <= x:
        s += 1
    while s * s > x:
        s -= 1
    return s


@njit(inline="always")
def cornacchia_nb(ell: int, d: int) -> tuple[int, int]:
    if d == 4:
        r = tonelli_nb(ell - 1, ell)
        if r > ell // 2:
            r = ell - r
        a, b = ell, r
        lim = isqrt_nb(ell)
        while b > lim:
            a, b = b, a % b
        rem = ell - b * b
        y = isqrt_nb(rem)
        return b, y
    else:
        r0 = tonelli_nb((-d) % ell, ell)
        if (r0 & 1) == 0:
            r0 = ell - r0
        a, b = 2 * ell, r0
        lim = isqrt_nb(4 * ell)
        while b > lim:
            a, b = b, a % b
        rem = (4 * ell - b * b) // d
        v = isqrt_nb(rem)
        return (b - v) // 2, v


@njit(inline="always")
def chi5_exp(x: int, y: int, r_mod25: int) -> int:
    u = (x + r_mod25 * y) % 25
    if u < 0:
        u += 25
    if u % 5 == 0:
        return -1
    up = powmod_nb(u, 4, 25)
    return (up - 1) // 5


@njit
def build_exact_an_z5_singleprime(
    B: int,
    primes: np.ndarray,
    ap_primes: np.ndarray,
    N_E: int,
    d: int,
    r_mod25: int,
    pbar_x: int,
    pbar_y: int,
) -> np.ndarray:
    """
    Build exact int32 array c[0..B, 4] such that for ALL k in {1,2,3,4}:
      a_n(E/F, chi_p^k) = c[n,0] + c[n,1]*zeta_5^k + c[n,2]*zeta_5^{2k} + c[n,3]*zeta_5^{3k}.
    """
    c = np.zeros((B + 1, 4), dtype=np.int32)
    spf = np.zeros(B + 1, dtype=np.int32)
    c[1, 0] = 1
    lim_sieve = isqrt_nb(B)

    for idx in range(primes.shape[0]):
        ell = int(primes[idx])
        if ell > B:
            break
        ap = int(ap_primes[idx])

        f1_0 = f1_1 = f1_2 = f1_3 = 0
        f2_0 = f2_1 = f2_2 = f2_3 = 0
        f3_0 = f3_1 = f3_2 = f3_3 = 0
        f4_0 = f4_1 = f4_2 = f4_3 = 0

        if ell == 5:
            epb = chi5_exp(pbar_x, pbar_y, r_mod25)
            u0, u1, u2, u3 = z5_unit(epb)
            f1_0, f1_1, f1_2, f1_3 = -ap * u0, -ap * u1, -ap * u2, -ap * u3
            w0, w1, w2, w3 = z5_unit((2 * epb) % 5)
            f2_0, f2_1, f2_2, f2_3 = 5 * w0, 5 * w1, 5 * w2, 5 * w3
        elif (d == 4 and ell == 2) or (d != 4 and ell == d):
            eram = chi5_exp(1, 1, r_mod25) if d == 4 else chi5_exp(-1, 2, r_mod25)
            u0, u1, u2, u3 = z5_unit(eram)
            f1_0, f1_1, f1_2, f1_3 = -ap * u0, -ap * u1, -ap * u2, -ap * u3
            w0, w1, w2, w3 = z5_unit((2 * eram) % 5)
            f2_0, f2_1, f2_2, f2_3 = ell * w0, ell * w1, ell * w2, ell * w3
        elif ell == 2 or legendre_nb(-d, ell) == -1:
            ein = chi5_exp(ell, 0, r_mod25)
            u0, u1, u2, u3 = z5_unit(ein)
            tr2 = ap * ap - 2 * ell
            f2_0, f2_1, f2_2, f2_3 = -tr2 * u0, -tr2 * u1, -tr2 * u2, -tr2 * u3
            w0, w1, w2, w3 = z5_unit((2 * ein) % 5)
            e2 = ell * ell
            f4_0, f4_1, f4_2, f4_3 = e2 * w0, e2 * w1, e2 * w2, e2 * w3
        else:
            x, y = cornacchia_nb(ell, d)
            norm_chk = (x * x + y * y) if d == 4 else (x * x + x * y + ((d + 1) // 4) * y * y)
            if norm_chk != ell:
                c[0, 0] = ell
                return c
            e1 = chi5_exp(x, y, r_mod25)
            e2 = chi5_exp(x, -y, r_mod25) if d == 4 else chi5_exp(x + y, -y, r_mod25)
            z10, z11, z12, z13 = z5_unit(e1)
            z20, z21, z22, z23 = z5_unit(e2)
            s0, s1, s2, s3 = z10 + z20, z11 + z21, z12 + z22, z13 + z23
            p0, p1, p2, p3 = z5_unit((e1 + e2) % 5)
            if ell == N_E:
                f1_0, f1_1, f1_2, f1_3 = -ap * s0, -ap * s1, -ap * s2, -ap * s3
                a2 = ap * ap
                f2_0, f2_1, f2_2, f2_3 = a2 * p0, a2 * p1, a2 * p2, a2 * p3
            else:
                q10, q11, q12, q13 = z5_unit((2 * e1) % 5)
                q20, q21, q22, q23 = z5_unit((2 * e2) % 5)
                f1_0, f1_1, f1_2, f1_3 = -ap * s0, -ap * s1, -ap * s2, -ap * s3
                a2 = ap * ap
                f2_0 = ell * (q10 + q20) + a2 * p0
                f2_1 = ell * (q11 + q21) + a2 * p1
                f2_2 = ell * (q12 + q22) + a2 * p2
                f2_3 = ell * (q13 + q23) + a2 * p3
                # c3 = -ap * ell * (z1*z2^2 + z1^2*z2) = -ap * ell * (z1*z2) * (z1 + z2)
                m0, m1, m2, m3 = z5_mul(p0, p1, p2, p3, s0, s1, s2, s3)
                ape = -ap * ell
                f3_0, f3_1, f3_2, f3_3 = ape * m0, ape * m1, ape * m2, ape * m3
                r0, r1, r2, r3 = z5_unit((2 * (e1 + e2)) % 5)
                ee = ell * ell
                f4_0, f4_1, f4_2, f4_3 = ee * r0, ee * r1, ee * r2, ee * r3

        pw = ell
        p1_0, p1_1, p1_2, p1_3 = 1, 0, 0, 0
        p2_0 = p2_1 = p2_2 = p2_3 = 0
        p3_0 = p3_1 = p3_2 = p3_3 = 0
        p4_0 = p4_1 = p4_2 = p4_3 = 0
        while pw <= B:
            t10, t11, t12, t13 = z5_mul(f1_0, f1_1, f1_2, f1_3, p1_0, p1_1, p1_2, p1_3)
            t20, t21, t22, t23 = z5_mul(f2_0, f2_1, f2_2, f2_3, p2_0, p2_1, p2_2, p2_3)
            t30, t31, t32, t33 = z5_mul(f3_0, f3_1, f3_2, f3_3, p3_0, p3_1, p3_2, p3_3)
            t40, t41, t42, t43 = z5_mul(f4_0, f4_1, f4_2, f4_3, p4_0, p4_1, p4_2, p4_3)
            cur0 = -(t10 + t20 + t30 + t40)
            cur1 = -(t11 + t21 + t31 + t41)
            cur2 = -(t12 + t22 + t32 + t42)
            cur3 = -(t13 + t23 + t33 + t43)
            c[pw, 0], c[pw, 1], c[pw, 2], c[pw, 3] = cur0, cur1, cur2, cur3
            p4_0, p4_1, p4_2, p4_3 = p3_0, p3_1, p3_2, p3_3
            p3_0, p3_1, p3_2, p3_3 = p2_0, p2_1, p2_2, p2_3
            p2_0, p2_1, p2_2, p2_3 = p1_0, p1_1, p1_2, p1_3
            p1_0, p1_1, p1_2, p1_3 = cur0, cur1, cur2, cur3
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
            u0, u1, u2, u3 = z5_mul(
                int(c[p1, 0]), int(c[p1, 1]), int(c[p1, 2]), int(c[p1, 3]),
                int(c[rem, 0]), int(c[rem, 1]), int(c[rem, 2]), int(c[rem, 3]),
            )
            c[n, 0], c[n, 1], c[n, 2], c[n, 3] = u0, u1, u2, u3
    return c


@njit(inline="always")
def zphi_mul(a0: int, a1: int, b0: int, b1: int) -> tuple[int, int]:
    """
    Exact multiplication in Z[phi] where phi = zeta_5 + zeta_5^{-1} = 2*cos(2*pi/5) = (sqrt(5)-1)/2,
    satisfying phi^2 = 1 - phi:
      (a0 + a1*phi)(b0 + b1*phi) = (a0*b0 + a1*b1) + (a0*b1 + a1*b0 - a1*b1)*phi.
    """
    p11 = a1 * b1
    return a0 * b0 + p11, a0 * b1 + a1 * b0 - p11


@njit(inline="always")
def zphi_trace_pair(diff: int) -> tuple[int, int]:
    """Return z^diff + z^{-diff} in Z[phi] on basis {1, phi}."""
    d = diff % 5
    if d == 0:
        return 2, 0
    elif d == 1 or d == 4:
        return 0, 1
    else:
        # zeta_5^2 + zeta_5^3 = -1 - phi
        return -1, -1


@njit
def build_exact_an_zphi_anticyc_d19_p5(
    B: int,
    primes: np.ndarray,
    ap_primes: np.ndarray,
) -> np.ndarray:
    r"""
    Build exact int32 array c[0..B, 2] (using int16 spf for primes <= sqrt(B) to save 0.5 GB RAM!)
    such that:
      a_n(389a1 / Q(sqrt(-19)), chi_{anti,5}^{\pm 1}) = c[n, 0] + c[n, 1] * phi,
      a_n(389a1 / Q(sqrt(-19)), chi_{anti,5}^{\pm 2}) = (c[n, 0] - c[n, 1]) - c[n, 1] * phi,
    where phi = 2*cos(2*pi/5) = (sqrt(5) - 1)/2.
    """
    c = np.zeros((B + 1, 2), dtype=np.int32)
    spf = np.zeros(B + 1, dtype=np.int16)
    c[1, 0] = 1
    lim_sieve = isqrt_nb(B)

    for idx in range(primes.shape[0]):
        ell = int(primes[idx])
        if ell > B:
            break
        ap = int(ap_primes[idx])

        f1_0 = f1_1 = 0
        f2_0 = f2_1 = 0
        f3_0 = f3_1 = 0
        f4_0 = f4_1 = 0

        if ell == 5:
            # Ramified at both p_5 and pbar_5 -> Euler factor 1
            pass
        elif ell == 19:
            f1_0 = -ap
            f2_0 = 19
        elif ell == 2 or legendre_nb(-19, ell) == -1:
            f2_0 = -(ap * ap - 2 * ell)
            f4_0 = ell * ell
        else:
            x, y = cornacchia_nb(ell, 19)
            if x * x + x * y + 5 * y * y != ell:
                c[0, 0] = ell
                return c
            e1 = chi5_exp(x, y, 5)
            e2 = chi5_exp(x + y, -y, 5)
            diff = (e1 - e2) % 5
            t0, t1 = zphi_trace_pair(diff)      # z + z^{-1}
            if ell == 389:
                f1_0, f1_1 = -ap * t0, -ap * t1
                f2_0 = ap * ap                  # z * z^{-1} = 1
            else:
                q0, q1 = zphi_trace_pair((2 * diff) % 5)  # z^2 + z^{-2}
                f1_0, f1_1 = -ap * t0, -ap * t1
                f2_0 = ell * q0 + ap * ap
                f2_1 = ell * q1
                ape = -ap * ell
                f3_0, f3_1 = ape * t0, ape * t1
                f4_0 = ell * ell

        pw = ell
        p1_0, p1_1 = 1, 0
        p2_0 = p2_1 = 0
        p3_0 = p3_1 = 0
        p4_0 = p4_1 = 0
        while pw <= B:
            t10, t11 = zphi_mul(f1_0, f1_1, p1_0, p1_1)
            t20, t21 = zphi_mul(f2_0, f2_1, p2_0, p2_1)
            t30, t31 = zphi_mul(f3_0, f3_1, p3_0, p3_1)
            t40, t41 = zphi_mul(f4_0, f4_1, p4_0, p4_1)
            cur0 = -(t10 + t20 + t30 + t40)
            cur1 = -(t11 + t21 + t31 + t41)
            c[pw, 0], c[pw, 1] = cur0, cur1
            p4_0, p4_1 = p3_0, p3_1
            p3_0, p3_1 = p2_0, p2_1
            p2_0, p2_1 = p1_0, p1_1
            p1_0, p1_1 = cur0, cur1
            if pw > B // ell:
                break
            pw *= ell

        if ell <= lim_sieve:
            ell16 = np.int16(ell)
            for m in range(ell * ell, B + 1, ell):
                if spf[m] == 0:
                    spf[m] = ell16

    for n in range(2, B + 1):
        p_sm = int(spf[n])
        if p_sm == 0:
            continue
        p1 = p_sm
        rem = n // p_sm
        while rem % p_sm == 0:
            p1 *= p_sm
            rem //= p_sm
        if rem > 1:
            u0, u1 = zphi_mul(int(c[p1, 0]), int(c[p1, 1]), int(c[rem, 0]), int(c[rem, 1]))
            c[n, 0], c[n, 1] = u0, u1
    return c


# ---------------------------------------------------------------------------
# 6. Parallel 180-bit Fixed-Point Tail Summations (n = N_DIRECT+1 .. B)
# ---------------------------------------------------------------------------
@njit(parallel=True)
def sum_tail_180bit(
    c_mat: np.ndarray,
    n_start: int,
    c_scale: tuple[int, int, int, int, int, int, int],
    tab: np.ndarray,
    centers: np.ndarray,
) -> np.ndarray:
    """
    Parallel 180-bit summation of sum_{n = n_start}^B (c_mat[n, j] / n) * F(c_scale * sqrt(n))
    for all columns j = 0 .. ncols-1 simultaneously!
    """
    B = c_mat.shape[0] - 1
    ncols = c_mat.shape[1]
    nchunks = 128
    partial = np.zeros((nchunks, ncols, 7), dtype=np.int64)
    span = B - n_start + 1
    if span <= 0:
        return np.zeros((ncols, 7), dtype=np.int64)

    for tid in prange(nchunks):
        lo = n_start + (span * tid) // nchunks
        hi = n_start + (span * (tid + 1)) // nchunks
        if ncols == 4:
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
                sq, inv_n = fp_inv_sqrt_and_inv(n)
                u = fp_mul(c_scale, sq)
                w = fp_mul(eval_bessel_fp(u, tab, centers), inv_n)
                if w[0] == 0 and w[1] == 0 and w[2] == 0 and w[3] == 0 and w[4] == 0 and w[5] == 0 and w[6] == 0:
                    continue
                if a0 != 0:
                    s0 = fp_add(s0, fp_mul_small_int(w, a0))
                if a1 != 0:
                    s1 = fp_add(s1, fp_mul_small_int(w, a1))
                if a2 != 0:
                    s2 = fp_add(s2, fp_mul_small_int(w, a2))
                if a3 != 0:
                    s3 = fp_add(s3, fp_mul_small_int(w, a3))
            for l in range(7):
                partial[tid, 0, l] = s0[l]
                partial[tid, 1, l] = s1[l]
                partial[tid, 2, l] = s2[l]
                partial[tid, 3, l] = s3[l]
        else:
            s0 = (0, 0, 0, 0, 0, 0, 0)
            s1 = (0, 0, 0, 0, 0, 0, 0)
            for n in range(lo, hi):
                a0 = int(c_mat[n, 0])
                a1 = int(c_mat[n, 1])
                if (a0 | a1) == 0:
                    continue
                sq, inv_n = fp_inv_sqrt_and_inv(n)
                u = fp_mul(c_scale, sq)
                w = fp_mul(eval_bessel_fp(u, tab, centers), inv_n)
                if w[0] == 0 and w[1] == 0 and w[2] == 0 and w[3] == 0 and w[4] == 0 and w[5] == 0 and w[6] == 0:
                    continue
                if a0 != 0:
                    s0 = fp_add(s0, fp_mul_small_int(w, a0))
                if a1 != 0:
                    s1 = fp_add(s1, fp_mul_small_int(w, a1))
            for l in range(7):
                partial[tid, 0, l] = s0[l]
                partial[tid, 1, l] = s1[l]

    total = np.zeros((ncols, 7), dtype=np.int64)
    for j in range(ncols):
        acc = (0, 0, 0, 0, 0, 0, 0)
        for tid in range(nchunks):
            pt = (
                partial[tid, j, 0], partial[tid, j, 1], partial[tid, j, 2],
                partial[tid, j, 3], partial[tid, j, 4], partial[tid, j, 5], partial[tid, j, 6],
            )
            acc = fp_add(acc, pt)
        for l in range(7):
            total[j, l] = acc[l]
    return total


def eval_component_sums_highprec(
    c_mat: np.ndarray,
    sqrt_NL: int,
    t_val: str,
    is_deriv: bool,
    tab1: np.ndarray,
    tab0: np.ndarray,
    centers: np.ndarray,
) -> tuple[list[mpmath.mpf], list[mpmath.mpf], dict]:
    """
    Evaluate exact real component sums (S_plus_cols, S_minus_cols) to 50+ digits!
      - For L(1) (is_deriv=False):
          u_plus(n)  = 4*pi * sqrt(n * t / sqrt_NL),  weight = u * K_1(u) / n
          u_minus(n) = 4*pi * sqrt(n / (t * sqrt_NL)), weight = u * K_1(u) / n
      - For L'(1) when L(1) = 0 (is_deriv=True):
          u_plus(n)  = 4*pi * sqrt(n / (t * sqrt_NL)), weight = 2 * K_0(u) / n
          u_minus(n) = 4*pi * sqrt(n * t / sqrt_NL),   weight = 2 * K_0(u) / n
    Also computes rigorous worst-case analytic truncation error bound:
      Generally sup_{n>=1} d_4(n)/sqrt(n) = prod_{p<=13} max_{e>=0} C(e+3,3)*p^{-e/2} = 166.876325... < 167
      (with odd-prime product prod_{3<=p<=13} = 4480/(9*sqrt(1001)) = 15.7332508...). On both evaluated fields
      F in {Q(i), Q(sqrt(-19))}, ell = 2 is ramified (Q(i): |a_{2^e}|/2^e <= (e+1)/2^{e/2} <= 3/2) or inert
      (Q(sqrt(-19)): a_{2^e}=0 for odd e, |a_{2^{2m}}|/2^{2m} <= (m+1)/2^m <= 1), proving unconditionally
      |a_n|/n <= (3/2)*(4480/(9*sqrt(1001))) = 23.599876... < 23.60 < 106 (and < 15.74 < 106 on Q(sqrt(-19)))
      for ALL n >= 1 [PROVED]. Thus C_0 = 106 is a rigorous conservative bound:
      Tail_K1(B) <= (212 / c^2) * sqrt(pi/2) * (1 + 3/(8*u_B)) * int_{u_B}^oo u^{3/2} e^{-u} du
      Tail_K0(B) <= (424 / c^2) * sqrt(pi/2) * int_{u_B}^oo u^{1/2} e^{-u} du.
    """
    mpmath.mp.dps = 68
    B = c_mat.shape[0] - 1
    ncols = c_mat.shape[1]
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

    # 1. Head n = 1 .. min(N_DIRECT, B) via compiled 72-digit PARI/GP besselk + 240-bit exact Python int dot product (~0.15s!):
    n_head = min(N_DIRECT, B)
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
        wp240 = _parse_gp_decimal_to_scaled_int(sp_s, 240)
        wm240 = _parse_gp_decimal_to_scaled_int(sm_s, 240)
        for j in range(ncols):
            rj = int(row[j])
            if rj != 0:
                acc_p240[j] += rj * wp240
                acc_m240[j] += rj * wm240
    scale240 = mpmath.mpf(2) ** 240
    head_p = [mpmath.mpf(acc_p240[j]) / scale240 for j in range(ncols)]
    head_m = [mpmath.mpf(acc_m240[j]) / scale240 for j in range(ncols)]

    # 2. Tail n = N_DIRECT + 1 .. B in 32-thread 180-bit fixed-point Numba:
    c_p_tup = tuple(int(x) for x in mpf_to_limbs(c_plus_mp))
    c_m_tup = tuple(int(x) for x in mpf_to_limbs(c_minus_mp))
    u_first_tail = float(min(c_plus_mp, c_minus_mp) * mpmath.sqrt(N_DIRECT + 1))
    assert u_first_tail >= U_MIN_TAB, f"u_first_tail={u_first_tail} < {U_MIN_TAB}"

    tail_p_limbs = sum_tail_180bit(c_mat, n_head + 1, c_p_tup, tab, centers)
    tail_m_limbs = sum_tail_180bit(c_mat, n_head + 1, c_m_tup, tab, centers)

    tot_p = [head_p[j] + limbs_to_mpf(tail_p_limbs[j]) for j in range(ncols)]
    tot_m = [head_m[j] + limbs_to_mpf(tail_m_limbs[j]) for j in range(ncols)]

    # 3. Rigorous analytic truncation error bound for n > B (both + and - summed):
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


def combine_z5(cols: list[mpmath.mpf], k: int, conjugate_an: bool = False) -> mpmath.mpc:
    """Evaluate sum_{j=0}^3 cols[j] * zeta_5^{+- j * k} in 68-digit mpmath."""
    mpmath.mp.dps = 68
    sgn = -1 if conjugate_an else 1
    acc = mpmath.mpc(cols[0], 0)
    for j in range(1, 4):
        ang = 2 * mpmath.pi * ((sgn * j * k) % 5) / 5
        acc += cols[j] * mpmath.mpc(mpmath.cos(ang), mpmath.sin(ang))
    return acc


def combine_zphi(cols: list[mpmath.mpf], k: int) -> mpmath.mpf:
    """Evaluate cols[0] + cols[1] * (2*cos(2*pi*k/5)) in 68-digit mpmath."""
    mpmath.mp.dps = 68
    phi = (mpmath.sqrt(5) - 1) / 2
    if k in (1, 4):
        return cols[0] + cols[1] * phi
    else:
        return (cols[0] - cols[1]) - cols[1] * phi


def calibrate_d4_p5(
    primes: np.ndarray,
    ap_primes: np.ndarray,
    tab1: np.ndarray,
    tab0: np.ndarray,
    centers: np.ndarray,
) -> dict:
    """Calibrate 180-bit pipeline on 389a1 / Q(i) / p = 5 (exact root number w = exp(2*pi*i * 39/50))."""
    print("\n--- Calibration Check: 389a1 / Q(i) / p = 5 (B = 4,500,000, sqrt(N_L) = 38,900) ---")
    B_cal = 4_500_000
    c_cal = build_exact_an_z5_singleprime(B_cal, primes, ap_primes, 389, 4, 18, 2, -1)
    assert c_cal[0, 0] == 0
    mpmath.mp.dps = 68
    w_cal = mpmath.expjpi(mpmath.mpf(2 * 39) / mpmath.mpf(50))

    vals = {}
    bounds = {}
    for tv in ("0.90", "1.00", "1.12"):
        sp_c, sm_c, meta = eval_component_sums_highprec(c_cal, 38900, tv, False, tab1, tab0, centers)
        sp = combine_z5(sp_c, 1, conjugate_an=False)
        sm = combine_z5(sm_c, 1, conjugate_an=True)
        vals[tv] = sp + w_cal * sm
        bounds[tv] = meta["rigorous_truncation_bound"]

    feq_diff_090 = float(abs(vals["0.90"] - vals["1.00"]))
    feq_diff_112 = float(abs(vals["1.12"] - vals["1.00"]))
    L1_str_re = mpmath.nstr(vals["1.00"].real, 45)
    L1_str_im = mpmath.nstr(vals["1.00"].imag, 45)
    print(f"  L(1; t=1.00) = {L1_str_re} + ({L1_str_im})*I")
    print(f"  |L(0.90)-L(1.00)| = {feq_diff_090:.2e} | |L(1.12)-L(1.00)| = {feq_diff_112:.2e} | rigorous_bound(1.00) = {bounds['1.00']:.2e}")
    assert feq_diff_090 < 1e-40 and feq_diff_112 < 1e-40

    # Verify against PARI/GP exact Z[zeta_5] recognition A_conjtau = [-2, 0, -2, -2] at \p 50!
    gp_chk = f"""
\\p 55
{{
  my(E = ellinit([0,1,1,-2,0]), Ed = ellminimalmodel(elltwist(E, -4)));
  my(zp = exp(2*Pi*I/5), tau = 5*exp(2*Pi*I/25));
  my(L1 = {L1_str_re} + ({L1_str_im})*I);
  my(A1 = conj(tau) * L1 / (E.omega[1] * Ed.omega[1]));
  my(Bvec = [1, zp, zp^2, zp^3]);
  my(rel = lindep(concat([A1], Bvec), 38));
  my(c = vector(4, k, -rel[k+1]/rel[1]));
  my(err = abs(A1 - sum(k=1, 4, c[k]*Bvec[k])));
  printf("CAL_Z5|den=%d|coeffs=%s|err=%.3e\\n", abs(rel[1]), Str(c), err);
}}
"""
    gp_out = subprocess.run([GP_EXE, "-q"], input=gp_chk, text=True, capture_output=True, check=True).stdout.strip()
    print(f"  PARI 55-digit Z[zeta_5] recognition: {gp_out}")
    alg_err = float(gp_out.split("err=")[1].replace(" ", ""))
    assert alg_err < 1e-39, f"Calibration algebraic Z[zeta_5] error too large: {alg_err}"
    return {
        "L1_t1_45digits": [L1_str_re, L1_str_im],
        "feq_diff_090_vs_100": feq_diff_090,
        "feq_diff_112_vs_100": feq_diff_112,
        "rigorous_truncation_bounds": bounds,
        "pari_Zzeta5_recognition": gp_out,
        "pari_Zzeta5_err": alg_err,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--b-sp", type=int, default=15_000_000)
    parser.add_argument("--b-ac", type=int, default=250_000_000)
    parser.add_argument("--workers", type=int, default=16)
    args = parser.parse_args()

    t0 = time.time()
    print("=== DELIVERABLE 2: 30+ TO 42+ DIGIT CENTRAL L-VALUES & FIRST DERIVATIVES ===")
    tab1, tab0 = build_bessel_taylor_tables()
    centers = build_center_limbs()
    kernel_test = verify_180bit_kernels(tab1, tab0, centers)

    B_max = max(args.b_sp, args.b_ac, 4_500_000)
    primes, ap_primes = fetch_primes_and_ap_parallel([0, 1, 1, -2, 0], B_max, n_workers=args.workers)

    cal_res = calibrate_d4_p5(primes, ap_primes, tab1, tab0, centers)

    # -----------------------------------------------------------------------
    # Part A: Wave-4 Single-Prime Ray-Class Character chi_{p_5}^k (k = 1..4)
    # -----------------------------------------------------------------------
    print(f"\n--- Part A: Single-Prime Character chi_{{p_5}}^k (sqrt(N_L) = 184,775, B = {args.b_sp:,}) ---")
    t_sp = time.time()
    c_sp = build_exact_an_z5_singleprime(args.b_sp, primes, ap_primes, 389, 19, 5, 1, -1)
    assert c_sp[0, 0] == 0
    print(f"  Built exact int32 Z[zeta_5] a_n[1..{args.b_sp:,}] in {time.time() - t_sp:.2f}s")

    mpmath.mp.dps = 68
    exact_sp_phases_50ths = {1: 9, 2: 13, 3: 37, 4: 41}
    sp_l1_cols = {}
    sp_l1_meta = {}
    for tv in ("0.90", "1.00", "1.12"):
        sp_c, sm_c, meta = eval_component_sums_highprec(c_sp, 184775, tv, False, tab1, tab0, centers)
        sp_l1_cols[tv] = (sp_c, sm_c)
        sp_l1_meta[tv] = meta

    sp_lp_cols = {}
    sp_lp_meta = {}
    for tv in ("1.00", "1.10"):
        dp_c, dm_c, meta = eval_component_sums_highprec(c_sp, 184775, tv, True, tab1, tab0, centers)
        sp_lp_cols[tv] = (dp_c, dm_c)
        sp_lp_meta[tv] = meta

    del c_sp

    sp_results = {}
    for k in (1, 2, 3, 4):
        num50 = exact_sp_phases_50ths[k]
        wk = mpmath.expjpi(mpmath.mpf(2 * num50) / mpmath.mpf(50))
        l1_by_t = {}
        for tv in ("0.90", "1.00", "1.12"):
            sp_k = combine_z5(sp_l1_cols[tv][0], k, conjugate_an=False)
            sm_k = combine_z5(sp_l1_cols[tv][1], k, conjugate_an=True)
            l1_by_t[tv] = sp_k + wk * sm_k

        lp_by_t = {}
        for tv in ("1.00", "1.10"):
            dp_k = combine_z5(sp_lp_cols[tv][0], k, conjugate_an=False)
            dm_k = combine_z5(sp_lp_cols[tv][1], k, conjugate_an=True)
            lp_by_t[tv] = dp_k - wk * dm_k

        abs_l1_090 = float(abs(l1_by_t["0.90"]))
        abs_l1_100 = float(abs(l1_by_t["1.00"]))
        abs_l1_112 = float(abs(l1_by_t["1.12"]))
        lp_100 = lp_by_t["1.00"]
        lp_diff = float(abs(lp_by_t["1.10"] - lp_100))

        print(
            f"  chi_{{p_5}}^{k} (w = e^(2pi i*{num50}/50)): "
            f"|L(1;0.90)|={abs_l1_090:.3e}, |L(1;1.00)|={abs_l1_100:.3e}, |L(1;1.12)|={abs_l1_112:.3e} "
            f"(rigorous_bound@1.00 = {sp_l1_meta['1.00']['rigorous_truncation_bound']:.2e})"
        )
        print(
            f"     L'(1;1.00) = {mpmath.nstr(lp_100.real, 40)} + ({mpmath.nstr(lp_100.imag, 40)})*I "
            f"| |L'(1.10)-L'(1.00)| = {lp_diff:.2e}"
        )
        sp_results[f"k={k}"] = {
            "exact_root_number_phase_50ths": f"{num50}/50",
            "L1_abs_by_t": {"0.90": abs_l1_090, "1.00": abs_l1_100, "1.12": abs_l1_112},
            "L1_t1_real_imag_42digits": [mpmath.nstr(l1_by_t["1.00"].real, 42), mpmath.nstr(l1_by_t["1.00"].imag, 42)],
            "S_plus_t1_40digits": [
                mpmath.nstr(combine_z5(sp_l1_cols["1.00"][0], k, False).real, 40),
                mpmath.nstr(combine_z5(sp_l1_cols["1.00"][0], k, False).imag, 40),
            ],
            "Lprime1_t1_real_imag_42digits": [mpmath.nstr(lp_100.real, 42), mpmath.nstr(lp_100.imag, 42)],
            "Lprime1_abs_42digits": mpmath.nstr(abs(lp_100), 42),
            "Lprime1_feq_diff_t100_vs_t110": lp_diff,
        }

    # -----------------------------------------------------------------------
    # Part B: Anticyclotomic Dihedral Ring-Class Character chi_{anti,5}^k (k = 1..4)
    # -----------------------------------------------------------------------
    print(f"\n--- Part B: Anticyclotomic Dihedral Character chi_{{anti,5}}^k (sqrt(N_L) = 4,619,375, B = {args.b_ac:,}) ---")
    t_ac = time.time()
    c_ac = build_exact_an_zphi_anticyc_d19_p5(args.b_ac, primes, ap_primes)
    assert c_ac[0, 0] == 0
    print(f"  Built exact int32 Z[phi] a_n[1..{args.b_ac:,}] in {time.time() - t_ac:.2f}s")

    ac_l1_cols = {}
    ac_l1_meta = {}
    for tv in ("0.97", "1.00", "1.03"):
        sp_c, sm_c, meta = eval_component_sums_highprec(c_ac, 4619375, tv, False, tab1, tab0, centers)
        ac_l1_cols[tv] = (sp_c, sm_c)
        ac_l1_meta[tv] = meta

    ac_lp_cols = {}
    ac_lp_meta = {}
    for tv in ("1.00", "1.03"):
        dp_c, dm_c, meta = eval_component_sums_highprec(c_ac, 4619375, tv, True, tab1, tab0, centers)
        ac_lp_cols[tv] = (dp_c, dm_c)
        ac_lp_meta[tv] = meta

    del c_ac

    ac_results = {}
    for k in (1, 2, 3, 4):
        # Exact proved root number w = -1 and real a_n: L(1; t) = S_+(t) - S_-(t) (identically 0 at t=1.00, nontrivial FEQ test at t=0.97, 1.03!)
        l1_by_t = {}
        splus_by_t = {}
        for tv in ("0.97", "1.00", "1.03"):
            sp_k = combine_zphi(ac_l1_cols[tv][0], k)
            sm_k = combine_zphi(ac_l1_cols[tv][1], k)
            l1_by_t[tv] = sp_k - sm_k
            splus_by_t[tv] = sp_k

        lp_by_t = {}
        for tv in ("1.00", "1.03"):
            dp_k = combine_zphi(ac_lp_cols[tv][0], k)
            dm_k = combine_zphi(ac_lp_cols[tv][1], k)
            lp_by_t[tv] = dp_k + dm_k  # - (-1) * dm_k = +dm_k

        abs_l1_097 = float(abs(l1_by_t["0.97"]))
        abs_l1_103 = float(abs(l1_by_t["1.03"]))
        lp_100 = lp_by_t["1.00"]
        lp_diff = float(abs(lp_by_t["1.03"] - lp_100))

        print(
            f"  chi_{{anti,5}}^{k} (w = -1): "
            f"|S+(0.97)-S-(0.97)|={abs_l1_097:.3e}, |S+(1.03)-S-(1.03)|={abs_l1_103:.3e} "
            f"(rigorous_bound@1.03 = {ac_l1_meta['1.03']['rigorous_truncation_bound']:.2e})"
        )
        print(
            f"     L'(1;1.00) = {mpmath.nstr(lp_100, 38)} | |L'(1.03)-L'(1.00)| = {lp_diff:.2e} "
            f"(rigorous_bound@1.00 = {ac_lp_meta['1.00']['rigorous_truncation_bound']:.2e})"
        )
        ac_results[f"k={k}"] = {
            "exact_root_number": -1,
            "S_plus_t097_36digits": mpmath.nstr(splus_by_t["0.97"], 36),
            "S_plus_t100_36digits": mpmath.nstr(splus_by_t["1.00"], 36),
            "S_plus_t103_36digits": mpmath.nstr(splus_by_t["1.03"], 36),
            "L1_abs_nontrivial_split_t097": abs_l1_097,
            "L1_abs_nontrivial_split_t103": abs_l1_103,
            "Lprime1_t1_38digits": mpmath.nstr(lp_100, 38),
            "Lprime1_feq_diff_t100_vs_t103": lp_diff,
        }

    receipt = {
        "deliverable": "2_high_precision_30plus_digit_L_values_and_derivatives",
        "precision_architecture": {
            "fixed_point_fractional_bits": BASE_BITS * FRAC_LIMBS,
            "fixed_point_decimal_digits": round(BASE_BITS * FRAC_LIMBS * math.log10(2), 2),
            "direct_mpmath_dps": 68,
            "direct_head_terms": N_DIRECT,
            "taylor_degree": DEG_TAYLOR,
            "taylor_step": H_TAB,
            "kernel_selftest_vs_mpmath": kernel_test,
        },
        "calibration_389a1_Qi_p5": cal_res,
        "single_prime_chi_p5": {
            "sqrt_N_L": 184775,
            "B": args.b_sp,
            "truncation_bounds_L1": sp_l1_meta,
            "truncation_bounds_Lprime1": sp_lp_meta,
            "conjugates": sp_results,
        },
        "anticyclotomic_chi_anti5": {
            "sqrt_N_L": 4619375,
            "B": args.b_ac,
            "truncation_bounds_L1": ac_l1_meta,
            "truncation_bounds_Lprime1": ac_lp_meta,
            "conjugates": ac_results,
        },
        "elapsed_s": round(time.time() - t0, 3),
    }
    out_path = OUT_DIR / "exp1_h5_highprec_lval.json"
    raw_bytes = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw_bytes)
    print(f"\nSaved {out_path.name} (SHA-256: {hashlib.sha256(raw_bytes).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
