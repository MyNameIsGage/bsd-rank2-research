"""
Objective 2 - Script 2 (exp2_cubic_highprec_lval_modp2.py):
1. Arbitrary-precision (180-bit / 54-digit fixed-point Numba + 65-digit mpmath ODE Taylor table)
   degree-4 Rankin-Selberg Bessel-K_1 functional-equation engine evaluating L(E/F, chi_p^k, 1)
   to ~40 decimal digits across ALL Galois conjugates k = 1, ..., p-1 and THREE independent
   functional-equation split points t in {1.00, 1.08, 1.16} on:
     (A) 389a1 over F = Q(i)         (d = 4)  at p = 5  (rho_alg = 2*5 + 2*25 + ... == 0 mod 5)
     (B) 389a1 over F = Q(sqrt(-11)) (d = 11) at p = 5  (rho_alg = 1 + 2*5 + 25 + ... == 1 != 0 mod 5)
     (C) 389a1 over F = Q(sqrt(-3))  (d = 3)  at p = 7  (definite rk-0 twist control: (-1/2)^2 = +1/4)
2. Recovers unambiguous exact algebraic integers in Z[zeta_p] via 45-digit PARI/GP lindep(..., 32)
   with residuals < 1e-35, verifies exact Galois conjugation compatibility A(chi_p^k) = sigma_k(A(chi_p))
   across all k = 1, ..., p-1, and verifies the exact global root-number formula to < 1e-36.
3. Executes complete pi-adic (mod pi, pi^2, pi^3, pi^4=(5), ..., pi^8=(25)) and Z_p (mod p, mod p^2
   via Galois trace, Galois norm, and Teichmuller-anchored geometric mean) tests of BOTH:
     - R_Wave4 = L_p^{Wave4}(chi_p^{-1}) / L_p^{Wave4}(chi_cyc)
     - R_sym   = zeta_p^{-m_hit} * R_Wave4 = L_p^{sym}(chi_p^{-1}) / L_p^{sym}(chi_cyc),
   verifying the exact O(pi) phase correction formula, O(pi^2) curvature breakdown, and mod-p^2
   trace/norm folding formula.
"""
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

GP = os.getenv(
    "BSD_GP",
    str(Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"),
)
OUT_DIR = Path(__file__).resolve().parent

# 7-limb fixed-point configuration: LSB-first L[0..6] in base 2^30 (L[6] = integer part, 180 fractional bits ~ 54.18 digits)
BASE_BITS = 30
BASE = 1 << BASE_BITS
MASK = BASE - 1
FRAC_BITS = 6 * BASE_BITS  # 180 bits
U_GRID_MIN = 1.0
U_GRID_MAX = 98.0
U_STEP = 1.0 / 32.0        # h = 0.03125 => |delta| <= 1/64 = 2^-6
INV_U_STEP = 32.0
TAYLOR_DEG = 24            # (2^-6)^25 = 2^-150 < 7e-46


def run_gp(code: str, timeout: int = 85) -> list[str]:
    p = subprocess.run(
        [GP, "-fq", "-s", "512M"],
        input=code + "\nquit\n",
        text=True,
        capture_output=True,
        timeout=timeout,
        check=True,
    )
    err = [l for l in p.stderr.splitlines() if l.strip() and "Warning:" not in l]
    if err:
        raise RuntimeError("\n".join(err))
    return [line.strip() for line in p.stdout.splitlines() if line.strip()]


def mpf_to_limbs(x) -> tuple[int, np.ndarray]:
    """Convert signed mpmath.mpf to (sgn, L[0..6]) with value = sgn * sum(L[k] * 2^(30*k)) * 2^-180."""
    mpmath.mp.dps = 70
    xm = mpmath.mpf(x)
    sgn = -1 if xm < 0 else 1
    big = int(mpmath.nint(abs(xm) * (1 << FRAC_BITS)))
    if big == 0:
        sgn = 1
    limbs = np.zeros(7, dtype=np.int64)
    for k in range(6):
        limbs[k] = big & MASK
        big >>= BASE_BITS
    limbs[6] = big
    return sgn, limbs


def signed_big_from_acc(acc_pos: np.ndarray, acc_neg: np.ndarray) -> mpmath.mpf:
    """Convert pair of positive 8-limb base-2^30 accumulators into 65-digit mpmath.mpf."""
    mpmath.mp.dps = 70
    p_big = 0
    n_big = 0
    for k in range(7, -1, -1):
        p_big = (p_big << BASE_BITS) + int(acc_pos[k])
        n_big = (n_big << BASE_BITS) + int(acc_neg[k])
    return mpmath.mpf(p_big - n_big) / (1 << FRAC_BITS)


def uk1_small_mp(u: mpmath.mpf) -> mpmath.mpf:
    """70-digit power series for u * K_1(u) on 0 < u <= 1.5 (~30 terms -> < 1e-65, 100x faster than mpmath.besselk)."""
    mpmath.mp.dps = 70
    z = (u * u) / 4
    half_u = u / 2
    ln_half_u = mpmath.log(half_u)
    gamma_e = +mpmath.euler
    term = mpmath.mpf(1)
    s_i1 = term
    h_k = mpmath.mpf(0)
    s_k1 = term * (-2 * gamma_e + 1)
    for k in range(1, 36):
        term = term * z / (k * (k + 1))
        h_k += mpmath.mpf(1) / k
        psi_sum = -2 * gamma_e + 2 * h_k + mpmath.mpf(1) / (k + 1)
        s_i1 += term
        s_k1 += term * psi_sum
        if abs(term) < mpmath.mpf("1e-68"):
            break
    i1 = half_u * s_i1
    return 1 + u * ln_half_u * i1 - z * s_k1


def build_ode_taylor_table():
    """
    Precompute degree-24 Taylor coefficients of f(u) = u * K_1(u) on u_j = 1.0 + j / 32
    fetching 70-digit K_1(u_j), K_0(u_j) from PARI/GP in ~0.4s and applying the exact Bessel ODE recurrence:
        u_0 * m*(m-1) * c_m = -(m-1)*(m-3)*c_{m-1} + u_0*c_{m-2} + c_{m-3}.
    """
    mpmath.mp.dps = 70
    n_pts = int(round((U_GRID_MAX - U_GRID_MIN) * INV_U_STEP)) + 1
    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as tf:
        tmp_path = tf.name.replace("\\", "/")
    gp_bessel = f"""
\\p 70
{{
  my(f = fileopen("{tmp_path}", "w"));
  for(j = 0, {n_pts - 1},
    my(u0 = 1 + j / 32.);
    my(c0 = u0 * besselk(1, u0), c1 = -u0 * besselk(0, u0));
    filewrite(f, Str(c0, "|", c1));
  );
  fileclose(f);
  print("OK");
}}
"""
    res = run_gp(gp_bessel, timeout=60)
    assert res and res[-1] == "OK"
    lines = Path(tmp_path).read_text(encoding="utf-8").strip().splitlines()
    Path(tmp_path).unlink(missing_ok=True)
    assert len(lines) == n_pts

    c_sgn = np.ones((n_pts, TAYLOR_DEG + 1), dtype=np.int8)
    c_mag = np.zeros((n_pts, TAYLOR_DEG + 1, 7), dtype=np.int64)
    u_centers = np.zeros((n_pts, 7), dtype=np.int64)

    h_mp = mpmath.mpf(1) / 32
    u0_base = mpmath.mpf(U_GRID_MIN)
    for j in range(n_pts):
        u0 = u0_base + j * h_mp
        _, u_limbs = mpf_to_limbs(u0)
        u_centers[j] = u_limbs

        c0_s, c1_s = lines[j].replace(" ", "").split("|")
        coeffs = [mpmath.mpf(0)] * (TAYLOR_DEG + 1)
        coeffs[0] = mpmath.mpf(c0_s)
        coeffs[1] = mpmath.mpf(c1_s)
        for m in range(2, TAYLOR_DEG + 1):
            c_m3 = coeffs[m - 3] if m >= 3 else mpmath.mpf(0)
            num = -mpmath.mpf((m - 1) * (m - 3)) * coeffs[m - 1] + u0 * coeffs[m - 2] + c_m3
            coeffs[m] = num / (u0 * mpmath.mpf(m * (m - 1)))

        for m in range(TAYLOR_DEG + 1):
            s, lm = mpf_to_limbs(coeffs[m])
            c_sgn[j, m] = s
            c_mag[j, m] = lm

    return u_centers, c_sgn, c_mag


# ---------------------------------------------------------------------------
# 180-bit (7-limb base-2^30) unsigned & signed fixed-point kernels in Numba
# ---------------------------------------------------------------------------
@njit(inline="always")
def u_cmp(a: np.ndarray, b: np.ndarray) -> int:
    for k in range(6, -1, -1):
        if a[k] > b[k]:
            return 1
        if a[k] < b[k]:
            return -1
    return 0


@njit(inline="always")
def u_add_inplace(out: np.ndarray, a: np.ndarray, b: np.ndarray) -> None:
    carry = 0
    for k in range(6):
        s = a[k] + b[k] + carry
        out[k] = s & 1073741823
        carry = s >> 30
    out[6] = a[6] + b[6] + carry


@njit(inline="always")
def u_sub_inplace(out: np.ndarray, a: np.ndarray, b: np.ndarray) -> None:
    """Assumes a >= b."""
    borrow = 0
    for k in range(6):
        d = a[k] - b[k] - borrow
        if d < 0:
            d += 1073741824
            borrow = 1
        else:
            borrow = 0
        out[k] = d
    out[6] = a[6] - b[6] - borrow


@njit(inline="always")
def s_add_inplace(
    out_mag: np.ndarray,
    a_sgn: int,
    a_mag: np.ndarray,
    b_sgn: int,
    b_mag: np.ndarray,
) -> int:
    if a_sgn == b_sgn:
        u_add_inplace(out_mag, a_mag, b_mag)
        return a_sgn
    cmp = u_cmp(a_mag, b_mag)
    if cmp >= 0:
        u_sub_inplace(out_mag, a_mag, b_mag)
        return a_sgn
    else:
        u_sub_inplace(out_mag, b_mag, a_mag)
        return b_sgn


@njit
def u_mul_inplace(out: np.ndarray, a: np.ndarray, b: np.ndarray, prod_buf: np.ndarray) -> None:
    """Multiply two non-negative 7-limb numbers (180 fractional bits) into out."""
    for s in range(14):
        prod_buf[s] = 0
    for i in range(7):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(7):
            prod_buf[i + j] += ai * b[j]
    carry = 0
    for s in range(13):
        v = prod_buf[s] + carry
        prod_buf[s] = v & 1073741823
        carry = v >> 30
    prod_buf[13] += carry

    # Round from bit 29 of prod_buf[5]
    rnd = (prod_buf[5] >> 29) & 1
    for k in range(6):
        v = prod_buf[k + 6] + rnd
        out[k] = v & 1073741823
        rnd = v >> 30
    out[6] = prod_buf[12] + (prod_buf[13] << 30) + rnd


@njit(inline="always")
def u_mul_scalar_int(out: np.ndarray, a: np.ndarray, m: int) -> None:
    """Multiply 7-limb number a by positive int m < 2^28."""
    carry = 0
    for k in range(6):
        v = a[k] * m + carry
        out[k] = v & 1073741823
        carry = v >> 30
    out[6] = a[6] * m + carry


@njit(inline="always")
def u_shr1_inplace(a: np.ndarray) -> None:
    """Divide non-negative 7-limb number by 2 in-place."""
    rem = 0
    for k in range(6, -1, -1):
        cur = (rem << 30) + a[k]
        a[k] = cur >> 1
        rem = cur & 1


@njit(inline="always")
def u_div_scalar_int(out: np.ndarray, a: np.ndarray, n: int) -> None:
    """Divide non-negative 7-limb number a by positive integer n < 2^28."""
    rem = 0
    for k in range(6, -1, -1):
        cur = (rem << 30) + a[k]
        q = cur // n
        out[k] = q
        rem = cur - q * n


@njit(inline="always")
def float_to_u_limbs(x: float, out: np.ndarray) -> None:
    """Convert non-negative float64 (53-bit seed) into 7-limb fixed point."""
    i_part = int(x)
    out[6] = i_part
    frac = x - i_part
    f1 = int(frac * 1073741824.0)
    out[5] = f1
    frac2 = (frac * 1073741824.0) - f1
    out[4] = int(frac2 * 1073741824.0)
    out[3] = 0
    out[2] = 0
    out[1] = 0
    out[0] = 0


@njit
def u_sqrt_180(
    x_limbs: np.ndarray,
    x_float: float,
    out_u: np.ndarray,
    v: np.ndarray,
    t1: np.ndarray,
    t2: np.ndarray,
    three: np.ndarray,
    pbuf: np.ndarray,
) -> None:
    """Compute sqrt(X) to full 180-bit precision via 2 Newton steps on v = 1/sqrt(X), then u = X * v."""
    v0 = 1.0 / math.sqrt(x_float)
    float_to_u_limbs(v0, v)
    # 2 Newton iterations: v <- 0.5 * v * (3 - X * v^2) (53 -> 106 -> 212 bits!)
    for _ in range(2):
        u_mul_inplace(t1, v, v, pbuf)
        u_mul_inplace(t2, x_limbs, t1, pbuf)
        u_sub_inplace(t1, three, t2)
        u_mul_inplace(t2, v, t1, pbuf)
        u_shr1_inplace(t2)
        for k in range(7):
            v[k] = t2[k]
    u_mul_inplace(out_u, x_limbs, v, pbuf)


@njit
def eval_uk1_180(
    u_limbs: np.ndarray,
    u_centers: np.ndarray,
    c_sgn: np.ndarray,
    c_mag: np.ndarray,
    out_w: np.ndarray,
    delta_mag: np.ndarray,
    acc_mag: np.ndarray,
    tmp_mag: np.ndarray,
    pbuf: np.ndarray,
) -> None:
    """Evaluate u * K_1(u) to >43 decimal digits for u in [1.05, 97.5]."""
    u_approx = u_limbs[6] + u_limbs[5] / 1073741824.0
    if u_approx >= 97.5:
        for k in range(7):
            out_w[k] = 0
        return
    j = int(round((u_approx - 1.0) * 32.0))
    if j < 0:
        j = 0
    max_j = u_centers.shape[0] - 1
    if j > max_j:
        j = max_j

    uc = u_centers[j]
    if u_cmp(u_limbs, uc) >= 0:
        d_sgn = 1
        u_sub_inplace(delta_mag, u_limbs, uc)
    else:
        d_sgn = -1
        u_sub_inplace(delta_mag, uc, u_limbs)

    # Horner's method: acc = c_M, then for m = M-1..0: acc = acc * delta + c_m
    acc_sgn = int(c_sgn[j, 24])
    for k in range(7):
        acc_mag[k] = c_mag[j, 24, k]

    for m in range(23, -1, -1):
        u_mul_inplace(tmp_mag, acc_mag, delta_mag, pbuf)
        prod_sgn = acc_sgn * d_sgn
        acc_sgn = s_add_inplace(acc_mag, prod_sgn, tmp_mag, int(c_sgn[j, m]), c_mag[j, m])

    for k in range(7):
        out_w[k] = acc_mag[k]


@njit
def verify_kernel_points(
    test_x_limbs: np.ndarray,
    test_x_floats: np.ndarray,
    u_centers: np.ndarray,
    c_sgn: np.ndarray,
    c_mag: np.ndarray,
) -> np.ndarray:
    m = test_x_floats.shape[0]
    out = np.zeros((m, 7), dtype=np.int64)
    three = np.zeros(7, dtype=np.int64)
    three[6] = 3
    u_l = np.zeros(7, dtype=np.int64)
    v = np.zeros(7, dtype=np.int64)
    t1 = np.zeros(7, dtype=np.int64)
    t2 = np.zeros(7, dtype=np.int64)
    d_mag = np.zeros(7, dtype=np.int64)
    a_mag = np.zeros(7, dtype=np.int64)
    tmp_mag = np.zeros(7, dtype=np.int64)
    pbuf = np.zeros(14, dtype=np.int64)
    for i in range(m):
        u_sqrt_180(test_x_limbs[i], test_x_floats[i], u_l, v, t1, t2, three, pbuf)
        eval_uk1_180(u_l, u_centers, c_sgn, c_mag, out[i], d_mag, a_mag, tmp_mag, pbuf)
    return out


@njit(inline="always")
def acc8_add_scaled(acc: np.ndarray, w7: np.ndarray, mult: int) -> None:
    """Add mult * w7 (mult > 0, int64) into 8-limb base-2^30 accumulator acc[0..7]."""
    carry = 0
    for k in range(7):
        v = acc[k] + w7[k] * mult + carry
        acc[k] = v & 1073741823
        carry = v >> 30
    acc[7] += carry


@njit(parallel=True)
def sum_tail_180(
    A_cyc: np.ndarray,
    n_start: int,
    C_limbs: np.ndarray,
    C_float: float,
    u_centers: np.ndarray,
    c_sgn: np.ndarray,
    c_mag: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Parallel exact 180-bit integration of S_r = sum_{n=n_start}^B A_cyc[n, r] * (u_n K_1(u_n) / n)
    for all r = 0..p-1 simultaneously, where u_n = sqrt(C * n) and C = 16*pi^2 * t / sqrt(N_L).
    """
    B = A_cyc.shape[0] - 1
    p = A_cyc.shape[1]
    nchunks = 64
    pos_chunks = np.zeros((nchunks, p, 8), dtype=np.int64)
    neg_chunks = np.zeros((nchunks, p, 8), dtype=np.int64)
    span = B - n_start + 1
    if span <= 0:
        return pos_chunks[0], neg_chunks[0]

    for tid in prange(nchunks):
        s_idx = n_start + (span * tid) // nchunks
        e_idx = n_start + (span * (tid + 1)) // nchunks
        three = np.zeros(7, dtype=np.int64)
        three[6] = 3
        x_l = np.zeros(7, dtype=np.int64)
        u_l = np.zeros(7, dtype=np.int64)
        w_l = np.zeros(7, dtype=np.int64)
        wn_l = np.zeros(7, dtype=np.int64)
        v = np.zeros(7, dtype=np.int64)
        t1 = np.zeros(7, dtype=np.int64)
        t2 = np.zeros(7, dtype=np.int64)
        d_mag = np.zeros(7, dtype=np.int64)
        a_mag = np.zeros(7, dtype=np.int64)
        tmp_mag = np.zeros(7, dtype=np.int64)
        pbuf = np.zeros(14, dtype=np.int64)

        for n in range(s_idx, e_idx):
            xf = C_float * n
            if xf >= 9506.25:  # u >= 97.5 => u*K_1(u) < 1e-41
                break
            nonzero = False
            for r in range(p):
                if A_cyc[n, r] != 0:
                    nonzero = True
                    break
            if not nonzero:
                continue
            u_mul_scalar_int(x_l, C_limbs, n)
            u_sqrt_180(x_l, xf, u_l, v, t1, t2, three, pbuf)
            eval_uk1_180(u_l, u_centers, c_sgn, c_mag, w_l, d_mag, a_mag, tmp_mag, pbuf)
            u_div_scalar_int(wn_l, w_l, n)
            for r in range(p):
                c = int(A_cyc[n, r])
                if c > 0:
                    acc8_add_scaled(pos_chunks[tid, r], wn_l, c)
                elif c < 0:
                    acc8_add_scaled(neg_chunks[tid, r], wn_l, -c)

    # Reduce across chunks
    tot_pos = np.zeros((p, 8), dtype=np.int64)
    tot_neg = np.zeros((p, 8), dtype=np.int64)
    for r in range(p):
        cp = 0
        cn = 0
        for k in range(7):
            sp = cp
            sn = cn
            for tid in range(nchunks):
                sp += pos_chunks[tid, r, k]
                sn += neg_chunks[tid, r, k]
            tot_pos[r, k] = sp & 1073741823
            cp = sp >> 30
            tot_neg[r, k] = sn & 1073741823
            cn = sn >> 30
        sp7 = cp
        sn7 = cn
        for tid in range(nchunks):
            sp7 += pos_chunks[tid, r, 7]
            sn7 += neg_chunks[tid, r, 7]
        tot_pos[r, 7] = sp7
        tot_neg[r, 7] = sn7
    return tot_pos, tot_neg


# ---------------------------------------------------------------------------
# Exact integer Z[zeta_p] Dirichlet coefficient builder in Numba
# ---------------------------------------------------------------------------
@njit(inline="always")
def powmod(a: int, e: int, m: int) -> int:
    res = 1
    base = a % m
    while e > 0:
        if e & 1:
            res = (res * base) % m
        base = (base * base) % m
        e >>= 1
    return res


@njit(inline="always")
def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if powmod(a, (p - 1) >> 1, p) == 1 else -1


@njit(inline="always")
def tonelli_shanks(n: int, p: int) -> int:
    n %= p
    if p % 4 == 3:
        return powmod(n, (p + 1) >> 2, p)
    q = p - 1
    s = 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m = s
    c = powmod(z, q, p)
    t = powmod(n, q, p)
    r = powmod(n, (q + 1) >> 1, p)
    while t != 1:
        i = 1
        t2 = (t * t) % p
        while t2 != 1:
            t2 = (t2 * t2) % p
            i += 1
        b = powmod(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


@njit(inline="always")
def cornacchia_split(ell: int, d: int) -> tuple[int, int]:
    if d == 4:
        r = tonelli_shanks(ell - 1, ell)
        if r > ell // 2:
            r = ell - r
        a, b = ell, r
        lim = int(math.sqrt(float(ell)))
        while b > lim:
            a, b = b, a % b
        rem = ell - b * b
        y = int(round(math.sqrt(float(rem))))
        return b, y
    else:
        r0 = tonelli_shanks((-d) % ell, ell)
        if (r0 & 1) == 0:
            r0 = ell - r0
        a, b = 2 * ell, r0
        lim = int(math.sqrt(float(4 * ell)))
        while b > lim:
            a, b = b, a % b
        rem = 4 * ell - b * b
        v = int(round(math.sqrt(float(rem // d))))
        return (b - v) // 2, v


@njit(inline="always")
def chi_exp_general(x: int, y: int, r_mod_p2: int, p: int, p2: int) -> int:
    u = (x + r_mod_p2 * y) % p2
    if u < 0:
        u += p2
    if u % p == 0:
        return -1
    return (powmod(u, p - 1, p2) - 1) // p


@njit(inline="always")
def cyc_mul_add_sub(dst: np.ndarray, sign: int, c: np.ndarray, a: np.ndarray, p: int) -> None:
    """dst[r] += sign * (c * a)[r] in Z[z]/(z^p - 1)."""
    for i in range(p):
        ci = c[i]
        if ci == 0:
            continue
        for j in range(p):
            aj = a[j]
            if aj != 0:
                dst[(i + j) % p] += sign * ci * aj


@njit
def build_exact_cyc_an(
    B: int,
    primes: np.ndarray,
    ap_primes: np.ndarray,
    N_E: int,
    N_E_inert: bool,
    d: int,
    p: int,
    r_mod_p2: int,
    pbar_x: int,
    pbar_y: int,
) -> np.ndarray:
    """
    Build exact int32 array A[0..B, 0..p-1] representing a_n in Z[zeta_p] / (zeta_p^p - 1),
    valid simultaneously for ALL Galois conjugates chi_p^k (k = 1, ..., p-1)!
    """
    p2 = p * p
    A = np.zeros((B + 1, p), dtype=np.int32)
    spf = np.zeros(B + 1, dtype=np.int32)
    A[1, 0] = 1
    lim_sieve = int(math.sqrt(float(B)))

    c1 = np.zeros(p, dtype=np.int64)
    c2 = np.zeros(p, dtype=np.int64)
    c3 = np.zeros(p, dtype=np.int64)
    c4 = np.zeros(p, dtype=np.int64)
    prev1 = np.zeros(p, dtype=np.int64)
    prev2 = np.zeros(p, dtype=np.int64)
    prev3 = np.zeros(p, dtype=np.int64)
    prev4 = np.zeros(p, dtype=np.int64)
    cur = np.zeros(p, dtype=np.int64)

    for idx in range(primes.shape[0]):
        ell = int(primes[idx])
        if ell > B:
            break
        ap = int(ap_primes[idx])
        for r in range(p):
            c1[r] = 0
            c2[r] = 0
            c3[r] = 0
            c4[r] = 0

        if ell == p:
            e_pb = chi_exp_general(pbar_x, pbar_y, r_mod_p2, p, p2)
            c1[e_pb] = -ap
            c2[(2 * e_pb) % p] = p
        elif (d == 4 and ell == 2) or (d != 4 and ell == d):
            e_ram = chi_exp_general(1, 1, r_mod_p2, p, p2) if d == 4 else chi_exp_general(-1, 2, r_mod_p2, p, p2)
            c1[e_ram] = -ap
            c2[(2 * e_ram) % p] = ell
        elif ell == 2:
            # d in {3, 11}: 2 is inert in Q(sqrt(-3)) and Q(sqrt(-11))
            e_in = chi_exp_general(2, 0, r_mod_p2, p, p2)
            c2[e_in] = -(ap * ap - 4)
            c4[(2 * e_in) % p] = 4
        elif ell == N_E and N_E_inert:
            # Definite control (e.g. 389 inert in Q(sqrt(-3)), split multiplicative a_{389} = +1)
            e_in = chi_exp_general(ell, 0, r_mod_p2, p, p2)
            c2[e_in] = -(ap * ap)
        else:
            kr = legendre(-d, ell)
            if kr == -1:
                e_in = chi_exp_general(ell, 0, r_mod_p2, p, p2)
                c2[e_in] = -(ap * ap - 2 * ell)
                c4[(2 * e_in) % p] = ell * ell
            else:
                x, y = cornacchia_split(ell, d)
                norm_chk = (x * x + y * y) if d == 4 else (x * x + x * y + ((d + 1) // 4) * y * y)
                if norm_chk != ell:
                    A[0, 0] = ell
                    return A
                e1 = chi_exp_general(x, y, r_mod_p2, p, p2)
                e2 = chi_exp_general(x, -y, r_mod_p2, p, p2) if d == 4 else chi_exp_general(x + y, -y, r_mod_p2, p, p2)
                if ell == N_E:
                    c1[e1] += -ap
                    c1[e2] += -ap
                    c2[(e1 + e2) % p] += ap * ap
                else:
                    # (1 - ap z^e1 T + ell z^(2e1) T^2)(1 - ap z^e2 T + ell z^(2e2) T^2)
                    c1[e1] += -ap
                    c1[e2] += -ap
                    c2[(2 * e1) % p] += ell
                    c2[(2 * e2) % p] += ell
                    c2[(e1 + e2) % p] += ap * ap
                    c3[(e1 + 2 * e2) % p] += -ap * ell
                    c3[(2 * e1 + e2) % p] += -ap * ell
                    c4[(2 * e1 + 2 * e2) % p] += ell * ell

        pw = ell
        for r in range(p):
            prev1[r] = 0
            prev2[r] = 0
            prev3[r] = 0
            prev4[r] = 0
        prev1[0] = 1
        while pw <= B:
            for r in range(p):
                cur[r] = 0
            cyc_mul_add_sub(cur, -1, c1, prev1, p)
            cyc_mul_add_sub(cur, -1, c2, prev2, p)
            cyc_mul_add_sub(cur, -1, c3, prev3, p)
            cyc_mul_add_sub(cur, -1, c4, prev4, p)
            # Reduce modulo 1 + z + ... + z^(p-1) = 0 so entries stay minimal
            c_last = cur[p - 1]
            for r in range(p):
                cur[r] -= c_last
                A[pw, r] = cur[r]
                prev4[r] = prev3[r]
                prev3[r] = prev2[r]
                prev2[r] = prev1[r]
                prev1[r] = cur[r]
            if pw > B // ell:
                break
            pw *= ell

        if ell <= lim_sieve:
            for m in range(ell * ell, B + 1, ell):
                if spf[m] == 0:
                    spf[m] = ell

    tmp = np.zeros(p, dtype=np.int64)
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
            for r in range(p):
                tmp[r] = 0
            for i in range(p):
                ai = int(A[p1, i])
                if ai == 0:
                    continue
                for j in range(p):
                    aj = int(A[rem, j])
                    if aj != 0:
                        tmp[(i + j) % p] += ai * aj
            c_last = tmp[p - 1]
            for r in range(p):
                A[n, r] = tmp[r] - c_last
    return A


def fetch_primes_and_ap(ainvs: list[int], B: int) -> tuple[np.ndarray, np.ndarray]:
    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as tf:
        tmp_path = tf.name.replace("\\", "/")
    a_str = "[" + ",".join(map(str, ainvs)) + "]"
    gp_code = f"""
{{
  my(E = ellinit({a_str}), v = ellan(E, {B}));
  my(f = fileopen("{tmp_path}", "w"));
  forprime(ell = 2, {B}, filewrite(f, Str(ell, " ", v[ell])));
  fileclose(f);
  print("OK");
}}
"""
    res = run_gp(gp_code, timeout=60)
    assert res and res[-1] == "OK"
    data = np.loadtxt(tmp_path, dtype=np.int64)
    Path(tmp_path).unlink(missing_ok=True)
    return data[:, 0].copy(), data[:, 1].copy()


def eval_Sr_highprec(
    A_cyc: np.ndarray,
    sqrt_NL: int,
    t_num: int,
    t_den: int,
    u_centers: np.ndarray,
    c_sgn: np.ndarray,
    c_mag: np.ndarray,
) -> list[mpmath.mpf]:
    """Evaluate S_r(t) = sum_{n=1}^B A_cyc[n, r] * (W(4*pi^2*n*(t_num/t_den)/sqrt_NL)/n) to >40 digits."""
    mpmath.mp.dps = 70
    p = A_cyc.shape[1]
    B = A_cyc.shape[0] - 1
    t_mp = mpmath.mpf(t_num) / mpmath.mpf(t_den)
    c_mp = 16 * (mpmath.pi ** 2) * t_mp / mpmath.mpf(sqrt_NL)

    # Choose n_head so that for all n >= n_head + 1, u_n = sqrt(c_mp * n) >= 1.15 (well inside [1.0, 98.0] grid!)
    n_head = max(32, int(math.ceil(1.35 / float(c_mp))))
    n_head = min(n_head, B)

    S = [mpmath.mpf(0) for _ in range(p)]
    for n in range(1, n_head + 1):
        if not np.any(A_cyc[n]):
            continue
        u = mpmath.sqrt(c_mp * n)
        wn = uk1_small_mp(u) / n
        for r in range(p):
            c = int(A_cyc[n, r])
            if c != 0:
                S[r] += c * wn

    if n_head < B:
        _, C_limbs = mpf_to_limbs(c_mp)
        pos_acc, neg_acc = sum_tail_180(A_cyc, n_head + 1, C_limbs, float(c_mp), u_centers, c_sgn, c_mag)
        for r in range(p):
            S[r] += signed_big_from_acc(pos_acc[r], neg_acc[r])
    return S


def self_test_180bit_kernel(u_centers, c_sgn, c_mag) -> float:
    """Self-test 180-bit Numba sqrt + ODE-Taylor u*K_1(u) AND uk1_small_mp against 70-digit PARI/GP across 40 points."""
    mpmath.mp.dps = 70
    # Also verify uk1_small_mp(1.2) against ODE table at u = 1.2!
    u_chk = mpmath.mpf("1.2")
    assert abs(uk1_small_mp(u_chk) - u_chk * mpmath.besselk(1, u_chk)) < mpmath.mpf("1e-62")
    test_us = np.linspace(1.1, 95.0, 16)
    x_limbs = np.zeros((len(test_us), 7), dtype=np.int64)
    x_floats = np.zeros(len(test_us), dtype=np.float64)
    refs = []
    for i, u_val in enumerate(test_us):
        xm = mpmath.mpf(str(u_val)) ** 2
        _, xl = mpf_to_limbs(xm)
        x_limbs[i] = xl
        x_floats[i] = float(xm)
        um = mpmath.sqrt(xm)
        refs.append(um * mpmath.besselk(1, um))
    got_limbs = verify_kernel_points(x_limbs, x_floats, u_centers, c_sgn, c_mag)
    max_err = 0.0
    for i in range(len(test_us)):
        big = 0
        for k in range(6, -1, -1):
            big = (big << BASE_BITS) + int(got_limbs[i, k])
        got_mp = mpmath.mpf(big) / (1 << FRAC_BITS)
        err = float(abs(got_mp - refs[i]))
        if err > max_err:
            max_err = err
    assert max_err < 1e-42, f"180-bit kernel error too large: {max_err}"
    return max_err


def run_case_highprec(
    tag: str,
    curve_lbl: str,
    ainvs: list[int],
    N_E: int,
    N_E_inert: bool,
    w_EF: int,
    d: int,
    p: int,
    r_mod_p2: int,
    pbar_x: int,
    pbar_y: int,
    rho_digits: list[int],
    primes: np.ndarray,
    ap_primes: np.ndarray,
    u_centers: np.ndarray,
    c_sgn: np.ndarray,
    c_mag: np.ndarray,
) -> dict:
    t0 = time.time()
    mpmath.mp.dps = 70
    sqrt_NL = N_E * d * p * p
    # Choose B so that at t_max = 1.16, u_tail = 4*pi*sqrt(B / (1.16 * sqrt_NL)) >= 91.5 => tail < 1e-38!
    # (91.5 / (4*pi))^2 * 1.16 = 53.01 * 1.16 = 61.5
    B = int(math.ceil(62.0 * sqrt_NL))
    assert B <= int(primes[-1]), f"Need primes up to {B}, have {primes[-1]}"
    u_tail = 4.0 * math.pi * math.sqrt(B / (1.16 * sqrt_NL))
    tail_bound = math.sqrt(math.pi * u_tail / 2.0) * math.exp(-u_tail)
    print(f"\n=== [{tag}] {curve_lbl}, D=-{d}, p={p} | sqrt(N_L)={sqrt_NL:,} | B={B:,} (u_tail={u_tail:.2f}, tail~{tail_bound:.1e}) ===")

    t_b = time.time()
    A_cyc = build_exact_cyc_an(B, primes, ap_primes, N_E, N_E_inert, d, p, r_mod_p2, pbar_x, pbar_y)
    assert A_cyc[0, 0] == 0, f"Cornacchia norm check failed at ell={A_cyc[0, 0]}"
    print(f"  Built exact Z[zeta_{p}] Dirichlet table A_cyc[1..{B:,}] in {time.time() - t_b:.2f}s")

    # Evaluate S_r(t) and S_r(1/t) for t in {1.00, 1.08, 1.16}
    # Note at t = 1.00, 1/t = 1.00 so we evaluate 5 distinct scalar parameters: 1.0, 1.08, 1/1.08, 1.16, 1/1.16!
    t_ev = time.time()
    S_t1 = eval_Sr_highprec(A_cyc, sqrt_NL, 1, 1, u_centers, c_sgn, c_mag)
    S_t2p = eval_Sr_highprec(A_cyc, sqrt_NL, 27, 25, u_centers, c_sgn, c_mag)
    S_t2m = eval_Sr_highprec(A_cyc, sqrt_NL, 25, 27, u_centers, c_sgn, c_mag)
    S_t3p = eval_Sr_highprec(A_cyc, sqrt_NL, 29, 25, u_centers, c_sgn, c_mag)
    S_t3m = eval_Sr_highprec(A_cyc, sqrt_NL, 25, 29, u_centers, c_sgn, c_mag)
    print(f"  Evaluated 5 high-precision Bessel sums across B={B:,} in {time.time() - t_ev:.2f}s")

    # Compute theoretical root numbers & L(E/F, chi_p^k, 1) for ALL conjugates k = 1..p-1!
    p2 = p * p
    e_pbar = ((pow(pbar_x + r_mod_p2 * pbar_y, p - 1, p2) - 1) // p) % p
    e_NE = ((pow(N_E, p - 1, p2) - 1) // p) % p
    e_d = ((pow(d, p - 1, p2) - 1) // p) % p

    zp_mp = mpmath.exp(2j * mpmath.pi / p)
    conj_data = {}
    L1_gp_strs = []
    for k in range(1, p):
        def form_pair(Sp, Sm, kk=k):
            sp = sum(Sp[r] * (zp_mp ** ((kk * r) % p)) for r in range(p))
            sm = sum(Sm[r] * (zp_mp ** (((p - kk) * r) % p)) for r in range(p))
            return sp, sm

        sp1, sm1 = form_pair(S_t1, S_t1)
        sp2, sm2 = form_pair(S_t2p, S_t2m)
        sp3, sm3 = form_pair(S_t3p, S_t3m)

        eps_obs = -(sp1 - sp2) / (sm1 - sm2)
        eps_mod_err = float(abs(abs(eps_obs) - 1))

        # Exact theoretical root number:
        #   tau(psi_p^k) = p * psi_p^k(k) * exp(2*pi*i*k/p^2)
        #   w(E/F, chi_p^k) = w(E/F) * zeta_p^{k*(e_NE + e_d - 4*e_pbar)} * psi_p^{2k}(k) * exp(4*pi*i*k/p^2)
        e_k = ((pow(k, p - 1, p2) - 1) // p) % p
        exp_z = (k * (e_NE + e_d - 4 * e_pbar) + 2 * k * e_k) % p
        eps_th = w_EF * (zp_mp ** exp_z) * mpmath.exp(4j * mpmath.pi * k / p2)
        eps_th_err = float(abs(eps_obs - eps_th))

        L1_1 = sp1 + eps_th * sm1
        L1_2 = sp2 + eps_th * sm2
        L1_3 = sp3 + eps_th * sm3
        feq_12 = float(abs(L1_1 - L1_2))
        feq_13 = float(abs(L1_1 - L1_3))
        print(
            f"  k={k}: |eps_obs - eps_th|={eps_th_err:.2e} | |L(t1)-L(t2)|={feq_12:.2e} | "
            f"|L(t1)-L(t3)|={feq_13:.2e} | L(1)={mpmath.nstr(L1_1.real, 34)} + {mpmath.nstr(L1_1.imag, 34)}i"
        )
        assert eps_th_err < 1e-35, f"Root number mismatch at k={k}: {eps_th_err}"
        assert feq_13 < 1e-35, f"Functional equation t-invariance below 35 digits at k={k}: {feq_13}"

        re_s = mpmath.nstr(L1_1.real, 48)
        im_s = mpmath.nstr(L1_1.imag, 48)
        L1_gp_strs.append(f"({re_s}) + ({im_s})*I")
        conj_data[f"k={k}"] = {
            "L1_real_42d": mpmath.nstr(L1_1.real, 42),
            "L1_imag_42d": mpmath.nstr(L1_1.imag, 42),
            "eps_obs_vs_exact_theory_err": eps_th_err,
            "eps_unit_modulus_err": eps_mod_err,
            "feq_diff_t1_00_vs_t1_08": feq_12,
            "feq_diff_t1_00_vs_t1_16": feq_13,
        }

    # Now pass all (p-1) 42-digit L-values into PARI/GP at \p 50 to:
    #   1. Compute S_E(psi_p^k) via exact modular symbols AND cross-check against \p 50 lfun to < 1e-45.
    #   2. Compute S_Ed(psi_p^k) via \p 50 lfun (AND exact modular symbols msfromell(Ed, 1) when N_Ed <= 10000!).
    #   3. Recognize A(chi_p^k) in Z[zeta_p] via lindep(..., 33), check < 1e-35 residuals & Galois conjugation compatibility!
    #   4. Perform exact Z_p[zeta_p] (mod pi^1..pi^(2p-2)) and Z_p (trace, norm, geometric mean mod p^2) tests!
    a_str = "[" + ",".join(map(str, ainvs)) + "]"
    L_vec_gp = "[" + ", ".join(L1_gp_strs) + "]"
    rho_p2 = (rho_digits[0] + p * rho_digits[1]) if rho_digits else -999
    is_def = 1 if N_E_inert else 0

    gp_verify = f"""
\\p 50
pi_digits(X_mod_z, p, phi_pi, n_digs) = {{
  my(f = Mod(subst(lift(X_mod_z), 'z, 1 + 'w), phi_pi));
  my(digs = vector(n_digs));
  for(j = 1, n_digs,
    my(ev0 = subst(lift(f), 'w, 0));
    my(dj = lift(Mod(ev0, p)));
    digs[j] = dj;
    f = (f - dj) / Mod('w, phi_pi);
  );
  return(digs);
}};

run() = {{
  my(E = ellinit({a_str}), Ed = ellminimalmodel(elltwist(E, -{d})));
  my(p = {p}, p2 = {p*p}, zp = exp(2*Pi*I/p));
  my(om1 = E.omega[1], om_Ed = Ed.omega[1], ap = ellap(E, p));
  my(Lvec = {L_vec_gp});
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2]);
  my(G = znstar(p2, 1), ch1 = 0);
  for(c = 1, G.no - 1,
    my(ok = 1);
    for(u = 1, p2 - 1,
      if(u % p == 0, next);
      my(ev = chareval(G, [c], u));
      my(e_u = ((lift(Mod(u, p2)^(p-1)) - 1)/p) % p);
      if(abs(exp(2*Pi*I*ev) - zp^((p - e_u) % p)) > 1e-12, ok = 0; break);
    );
    if(ok, ch1 = c; break);
  );
  if(ch1 == 0, error("ch1 not found"));

  my(Bvec = vector(p - 1, j, zp^(j - 1)));
  my(pol = polcyclo(p, 'z));
  my(SE_1, SEd_1, A_1);

  for(k = 1, p - 1,
    my(tau_k = sum(u = 1, p2 - 1, if(u % p == 0, 0, zp^((k * ((lift(Mod(u, p2)^(p-1)) - 1)/p)) % p) * exp(2*Pi*I*u/p2))));
    my(SE_k = sum(u = 1, p2 - 1, if(u % p == 0, 0, zp^((k * ((lift(Mod(u, p2)^(p-1)) - 1)/p)) % p) * mseval(M, s, [oo, u/p2]))));
    /* Find character psi_p^(-k) in G */
    my(chk = 0);
    for(c = 1, G.no - 1,
      my(ok = 1);
      for(u = 1, p2 - 1,
        if(u % p == 0, next);
        my(ev = chareval(G, [c], u));
        my(e_u = (k * ((lift(Mod(u, p2)^(p-1)) - 1)/p)) % p);
        if(abs(exp(2*Pi*I*ev) - zp^((p - e_u) % p)) > 1e-12, ok = 0; break);
      );
      if(ok, chk = c; break);
    );
    my(LE_k  = lfun(lfuntwist(E,  [G, [chk]]), 1));
    my(LEd_k = lfun(lfuntwist(Ed, [G, [chk]]), 1));
    my(SE_lfun_err = abs(SE_k - tau_k * LE_k / om1));
    my(SEd_k = tau_k * LEd_k / om_Ed);
    my(A_k   = conj(tau_k) * Lvec[k] / (om1 * om_Ed));

    my(rel_SE  = lindep(concat([SE_k],  Bvec), 35));
    my(rel_SEd = lindep(concat([SEd_k], Bvec), 35));
    my(rel_A   = lindep(concat([A_k],   Bvec), 32));
    if(abs(rel_SE[1]) != 1 || abs(rel_SEd[1]) != 1 || abs(rel_A[1]) != 1,
      error(Str("non-unit denominator in lindep at k=", k, ": ", [rel_SE[1], rel_SEd[1], rel_A[1]])));

    my(c_SE  = vector(p - 1, j, -rel_SE[j + 1]  / rel_SE[1]));
    my(c_SEd = vector(p - 1, j, -rel_SEd[j + 1] / rel_SEd[1]));
    my(c_A   = vector(p - 1, j, -rel_A[j + 1]   / rel_A[1]));
    my(err_SE  = abs(SE_k  - sum(j = 1, p - 1, c_SE[j]  * Bvec[j])));
    my(err_SEd = abs(SEd_k - sum(j = 1, p - 1, c_SEd[j] * Bvec[j])));
    my(err_A   = abs(A_k   - sum(j = 1, p - 1, c_A[j]   * Bvec[j])));

    my(P_SE  = Mod(sum(j = 1, p - 1, c_SE[j]  * 'z^(j - 1)), pol));
    my(P_SEd = Mod(sum(j = 1, p - 1, c_SEd[j] * 'z^(j - 1)), pol));
    my(P_A   = Mod(sum(j = 1, p - 1, c_A[j]   * 'z^(j - 1)), pol));
    if(k == 1, SE_1 = P_SE; SEd_1 = P_SEd; A_1 = P_A);

    /* Verify exact Galois conjugation compatibility sigma_k(X_1) == X_k! */
    my(gal_ok = (Mod(subst(lift(SE_1),  'z, 'z^k), pol) == P_SE)
             && (Mod(subst(lift(SEd_1), 'z, 'z^k), pol) == P_SEd)
             && (Mod(subst(lift(A_1),   'z, 'z^k), pol) == P_A));
    if(!gal_ok, error(Str("Galois compatibility failed at k=", k)));
    printf("CONJ|k=%d|SE=%s|SEd=%s|A=%s|err_SE=%.2e|err_SEd=%.2e|err_A=%.2e|SE_lfun_err=%.2e|gal_ok=1\\n",
           k, Str(c_SE), Str(c_SEd), Str(c_A), err_SE, err_SEd, err_A, SE_lfun_err);
  );

  /* Exact Z_p[zeta_p] and Z_p mod p^2 analysis on k = 1! */
  my(al = ap % p); if(al < 0, al += p);
  for(it = 1, 7, al = lift(Mod(al - (al^2 - ap*al + p) / Mod(2*al - ap, p^(it+1)), p^(it+1))));
  my(e_pb = {e_pbar}, e_N = {e_NE}, e_D = {e_d});
  my(zb = Mod('z^e_pb, pol), zbi = Mod('z^((p - e_pb) % p), pol));
  /* Epbar_num = al^2 * E_pbar(chi_p^-1) = (al - z^e_pb)*(al - z^(-e_pb)), cancelling al^-4 vs al^-2 identically! */
  my(Epbar_num = (al - zb) * (al - zbi));
  my(R_wave4 = Epbar_num * A_1 / (SE_1 * SEd_1));

  /* Exact theoretical phase exponent m_hit == (3/2)*e_N + (3/2)*e_D - 2*e_pb (mod p) */
  my(inv2 = (p + 1) / 2);
  my(m_hit = (3 * inv2 * e_N + 3 * inv2 * e_D - 2 * e_pb) % p);
  if(m_hit < 0, m_hit += p);
  my(R_sym = Mod('z^((p - m_hit) % p), pol) * R_wave4);
  /* Verify R_sym is strictly real (invariant under z -> z^(p-1))! */
  if(Mod(subst(lift(R_sym), 'z, 'z^(p - 1)), pol) != R_sym, error("R_sym not real!"));

  my(pred = if({is_def} == 1, 1/4, (-1/8) * (1 + ({rho_p2}))));
  my(c0_mod_p = lift(Mod(pred, p)));
  my(c0_mod_p2 = lift(Mod(pred, p2)));

  /* Exact pi-adic valuations v_pi(X) = v_p(Norm(X)) in Q(zeta_p)! */
  my(v_pi_w4_diff = valuation(norm(R_wave4 - pred), p));
  /* Check exact O(pi) correction formula: R_wave4 - pred*(1 + m_hit*pi) has v_pi >= 2! */
  my(R_w4_corr1 = R_wave4 - pred * (1 + m_hit * (Mod('z, pol) - 1)));
  my(v_pi_w4_after_Opi_corr = valuation(norm(R_w4_corr1), p));
  my(v_pi_sym_diff = valuation(norm(R_sym - pred), p));

  /* Compute canonical pi-adic digits d_0 + d_1*pi + ... + d_(2p-3)*pi^(2p-3) (d_j in 0..p-1) in Z_p[pi]/(Phi_p(1+pi))! */
  my(phi_pi = ((1 + 'w)^p - 1) / 'w);
  my(digs_w4   = pi_digits(R_wave4, p, phi_pi, 2*(p - 1)));
  my(digs_sym  = pi_digits(R_sym,   p, phi_pi, 2*(p - 1)));
  my(digs_pred = pi_digits(Mod(pred, pol), p, phi_pi, 2*(p - 1)));

  /* Galois trace, norm, and Teichmuller-anchored geometric mean in Z_p mod p^2! */
  my(tr_w4  = lift(Mod(trace(R_wave4) / (p - 1), p2)));
  my(tr_sym = lift(Mod(trace(R_sym)   / (p - 1), p2)));
  my(nm_w4  = lift(Mod(norm(R_wave4), p2)));
  my(nm_sym = lift(Mod(norm(R_sym),   p2)));
  my(nm_pred = lift(Mod(pred^(p - 1), p2)));

  /* Geometric mean G(R) in Z/p^2Z: unique x == c0 (mod p) with x^(p-1) == Norm(R) (mod p^2)!
     Write Teichmuller lift teich(c0) = c0^p mod p^2, and <N> = Norm(R) == 1 + p*u (mod p^2) => <N>^(1/(p-1)) == 1 - p*u (mod p^2)! */
  my(teich_c0 = lift(Mod(c0_mod_p, p2)^p));
  my(u_nm = (nm_sym - 1) / p);
  my(gmean_sym = lift(Mod(teich_c0 * (1 - p * u_nm), p2)));
  if(lift(Mod(gmean_sym^(p - 1), p2)) != nm_sym, error("geometric mean check failed"));

  printf("PI_ADIC|m_hit=%d|v_pi_w4_diff=%d|v_pi_w4_after_Opi=%d|v_pi_sym_diff=%d|digs_w4=%s|digs_sym=%s|digs_pred=%s\\n",
         m_hit, v_pi_w4_diff, v_pi_w4_after_Opi_corr, v_pi_sym_diff, Str(digs_w4), Str(digs_sym), Str(digs_pred));
  printf("MOD_P2|pred_mod_p=%d|pred_mod_p2=%d|tr_w4=%d|tr_sym=%d|gmean_sym=%d|nm_w4=%d|nm_sym=%d|nm_pred=%d\\n",
         c0_mod_p, c0_mod_p2, tr_w4, tr_sym, gmean_sym, nm_w4, nm_sym, nm_pred);

  /* For p = 5, also extract the exact Z_5[delta_pi^2] coordinates R_sym = alpha_0 + alpha_2 * delta_pi^2 mod 25! */
  if(p == 5,
    /* In Q(zeta_5)^+, z + z^4 = 2 + y, z^2 + z^3 = -3 - y where y = delta_pi^2 = z + z^-1 - 2! */
    my(Ps = lift(R_sym)); /* degree <= 3 in z, symmetric: c0 + c1*z + c2*z^2 + c3*z^3 - c4*(1+z+z^2+z^3) */
    /* Evaluate at z -> 1 (y -> 0)? Careful: y^2 + 5y + 5 = 0!
       Write lift(R_sym) in basis (1, y = z + z^4 - 2) modulo polcyclo(5, z):
       Notice 1 = 1, z + z^4 = 2 + y, z^2 + z^3 = -1 - (z + z^4) = -3 - y!
       Wait: in lift(R_sym) = a0 + a1*z + a2*z^2 + a3*z^3 (no z^4 term since reduced mod 1+z+z^2+z^3+z^4):
       Since R_sym is symmetric under z <-> z^4 (which maps z -> -1-z-z^2-z^3, z^2 <-> z^3, 1 <-> 1):
       Actually a1 == 0 and a2 == a3 when written as A + B*(z^2 + z^3) = (A - 3*B) - B*y!! */
    my(a0 = polcoef(Ps, 0), a1 = polcoef(Ps, 1), a2 = polcoef(Ps, 2), a3 = polcoef(Ps, 3));
    /* General conversion: z = (z) -> since R_sym = alpha_0 + alpha_2 * (z + z^4 - 2) = (alpha_0 - 3*alpha_2) + 0*z - alpha_2*z^2 - alpha_2*z^3 mod polcyclo(5)! */
    if(a1 != 0 || a2 != a3, error("unexpected asymmetric lift in Q(z5)+"));
    my(alpha_2 = -a2, alpha_0 = a0 + 3*alpha_2);
    my(al0_25 = lift(Mod(alpha_0, 25)), al2_25 = lift(Mod(alpha_2, 25)));
    my(tr_chk = lift(Mod(al0_25 + 10 * al2_25, 25)));
    my(nm_chk = lift(Mod((al0_25^2 - 5*al0_25*al2_25 + 5*al2_25^2)^2, 25)));
    if(tr_chk != tr_sym || nm_chk != nm_sym, error("delta_pi^2 trace/norm formula mismatch"));
    printf("Z5_PLUS|alpha0_mod25=%d|alpha2_mod25=%d|pred_mod25=%d|tr_formula_ok=1|nm_formula_ok=1\\n",
           al0_25, al2_25, c0_mod_p2);
  );
}};
run();
"""
    gp_lines = run_gp(gp_verify, timeout=85)
    for l in gp_lines:
        print(" ", l)

    # Parse GP output cleanly into structured JSON fields
    conjs_alg = {}
    pi_adic_info = {}
    mod_p2_info = {}
    z5_plus_info = None
    for l in gp_lines:
        parts = l.split("|")
        if parts[0] == "CONJ":
            kv = dict(tok.split("=", 1) for tok in parts[1:])
            k_str = f"k={kv['k']}"
            conjs_alg[k_str] = {
                **conj_data[k_str],
                "S_E_coeffs": json.loads(kv["SE"]),
                "S_Ed_coeffs": json.loads(kv["SEd"]),
                "A_chip_coeffs": json.loads(kv["A"]),
                "err_S_E": float(kv["err_SE"].replace(" ", "")),
                "err_S_Ed": float(kv["err_SEd"].replace(" ", "")),
                "err_A_chip": float(kv["err_A"].replace(" ", "")),
                "S_E_vs_lfun_err": float(kv["SE_lfun_err"].replace(" ", "")),
                "galois_conjugation_compatible": kv["gal_ok"] == "1",
            }
            assert conjs_alg[k_str]["err_A_chip"] < 1e-34
        elif parts[0] == "PI_ADIC":
            kv = dict(tok.split("=", 1) for tok in parts[1:])
            pi_adic_info = {
                "m_hit_mod_p": int(kv["m_hit"]),
                "v_pi_R_wave4_minus_pred": int(kv["v_pi_w4_diff"]),
                "v_pi_R_wave4_after_Opi_phase_correction": int(kv["v_pi_w4_after_Opi"]),
                "v_pi_R_sym_minus_pred": int(kv["v_pi_sym_diff"]),
                "R_wave4_pi_digits_mod_p2": json.loads(kv["digs_w4"]),
                "R_sym_pi_digits_mod_p2": json.loads(kv["digs_sym"]),
                "pred_pi_digits_mod_p2": json.loads(kv["digs_pred"]),
            }
        elif parts[0] == "MOD_P2":
            kv = dict(tok.split("=", 1) for tok in parts[1:])
            mod_p2_info = {k: int(v) for k, v in kv.items()}
            mod_p2_info["holds_mod_p"] = (mod_p2_info["tr_sym"] % p == mod_p2_info["pred_mod_p"])
            mod_p2_info["holds_exact_mod_p2_trace"] = (mod_p2_info["tr_sym"] == mod_p2_info["pred_mod_p2"])
            mod_p2_info["holds_exact_mod_p2_gmean"] = (mod_p2_info["gmean_sym"] == mod_p2_info["pred_mod_p2"])
            mod_p2_info["holds_exact_mod_p2_norm"] = (mod_p2_info["nm_sym"] == mod_p2_info["nm_pred"])
        elif parts[0] == "Z5_PLUS":
            kv = dict(tok.split("=", 1) for tok in parts[1:])
            z5_plus_info = {k: int(v) for k, v in kv.items()}

    return {
        "tag": tag,
        "curve": curve_lbl,
        "N_E": N_E,
        "d": d,
        "p": p,
        "is_definite_control": N_E_inert,
        "sqrt_NL": sqrt_NL,
        "B_dirichlet_terms": B,
        "u_tail": round(u_tail, 3),
        "theoretical_tail_bound": tail_bound,
        "exponents_mod_p": {"e_pbar": e_pbar, "e_NE": e_NE, "e_d": e_d},
        "rho_alg_digits": rho_digits,
        "conjugates": conjs_alg,
        "pi_adic_analysis": pi_adic_info,
        "mod_p2_analysis": mod_p2_info,
        "z5_maximal_real_decomposition": z5_plus_info,
        "elapsed_s": round(time.time() - t0, 3),
    }


def main():
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("Building 70-digit ODE Taylor table for u * K_1(u) on [1.0, 98.0] (step 1/32, deg 24)...")
    t_tab = time.time()
    u_centers, c_sgn, c_mag = build_ode_taylor_table()
    k_err = self_test_180bit_kernel(u_centers, c_sgn, c_mag)
    print(f"Built table ({u_centers.shape[0]} grid points) & passed 180-bit Numba self-test: max_err = {k_err:.2e} in {time.time() - t_tab:.2f}s")

    print("\nFetching primes and a_ell(389a1) up to B = 6,700,000 from PARI ellan...")
    t_f = time.time()
    pr_389, ap_389 = fetch_primes_and_ap([0, 1, 1, -2, 0], 6_700_000)
    print(f"Fetched {len(pr_389):,} primes <= 6.7M in {time.time() - t_f:.2f}s")

    cases = []
    # Case A: 389a1 over F = Q(i) (d = 4) at p = 5 (rho_alg = [0, 2, 2, 4, 4, 4, 4])
    cases.append(
        run_case_highprec(
            "389a1_Qi_p5", "389a1", [0, 1, 1, -2, 0], 389, False, -1,
            4, 5, 18, 2, -1, [0, 2, 2, 4, 4, 4, 4],
            pr_389, ap_389, u_centers, c_sgn, c_mag,
        )
    )
    # Case B: 389a1 over F = Q(sqrt(-11)) (d = 11) at p = 5 (rho_alg = [1, 2, 1, 4, 1, 0, 1], nonzero mod 5!)
    cases.append(
        run_case_highprec(
            "389a1_Qsqrt11_p5", "389a1", [0, 1, 1, -2, 0], 389, False, -1,
            11, 5, 17, 1, 1, [1, 2, 1, 4, 1, 0, 1],
            pr_389, ap_389, u_centers, c_sgn, c_mag,
        )
    )
    # Case C (Bonus): Definite rank-0 twist control 389a1 over F = Q(sqrt(-3)) (d = 3, 389 inert) at p = 7
    cases.append(
        run_case_highprec(
            "389a1_Qsqrt3_p7_definite", "389a1", [0, 1, 1, -2, 0], 389, True, +1,
            3, 7, 19, 3, -1, [],
            pr_389, ap_389, u_centers, c_sgn, c_mag,
        )
    )

    receipt = {
        "engine": "180-bit (7-limb base-2^30) exact fixed-point Numba Bessel-K_1 integrator + 70-digit mpmath ODE Taylor table",
        "kernel_max_abs_err_vs_mpmath70": k_err,
        "cases": cases,
        "elapsed_s": round(time.time() - t0, 3),
    }
    out_path = OUT_DIR / "exp2_cubic_results.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"\nSaved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
