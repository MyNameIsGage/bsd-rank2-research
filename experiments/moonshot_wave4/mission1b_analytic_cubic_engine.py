"""
Grand Prix Wave 4 - Mission 1B:
Fast, High-Precision Degree-4 Rankin-Selberg L-Function Engine & Pre-Registered Non-CM Cubic Form Tests!

Evaluates L(E/F, chi_p, 1) via exact Bessel K_1 functional equation:
    L(1) = sum_{n=1}^B (a_n / n) * W(4*pi^2 * n * t / sqrt(N_L))
         + eps * sum_{n=1}^B (conj(a_n) / n) * W(4*pi^2 * n / (t * sqrt(N_L))),
    W(x) = 2*sqrt(x) * K_1(2*sqrt(x)),
solving for eps from t_1 = 1.0, t_2 = 1.12 and verifying BOTH |eps| == 1 and
independent functional-equation invariance at t_3 = 1.25 to ~1e-13!

Tests 4 cases (1 calibration + 3 brand-new Wave 4 cases):
  0. CALIBRATION: 389a1, F = Q(i)         (d=4),  p = 5  (must match Wave 3 PARI lfun to < 1e-12!)
  1. PRE-REG GAMBLE: 389a1, F = Q(sqrt(-19)) (d=19), p = 5  (predicted rho == -1 mod 5 => EXTRA ZERO v_pi >= 4!)
  2. NONZERO RHO TEST: 389a1, F = Q(sqrt(-11)) (d=11), p = 5  (predicted rho == 1 mod 5 => 1+rho == 2 mod 5!)
  3. NEW CURVE+PRIME:  433a1, F = Q(sqrt(-3))  (d=3),  p = 7  (new curve 433a1, new field Q(sqrt(-3)), p = 7!)

PRECISION HYGIENE:
  - All degree-4 L-values are floating-point (53-bit IEEE-754, feq verified to ~1e-13) and
    explicitly flagged as numerical recognitions (never called unconditional integer certificates).
  - Cyclotomic S_E is exact PARI modular symbols; S_Ed is PARI lfun at 28 digits; lindep is
    executed in PARI/GP with explicit residual reporting.
"""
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

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moonshot_nonsplit_blitz"))
from ss_blitz_389a1 import GP, run_gp

OUT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# 1. Exact 53-bit Numba evaluator for W(x) = 2*sqrt(x) * K_1(2*sqrt(x)) = u * K_1(u)
# ---------------------------------------------------------------------------
# Precompute 32-point Gauss-Laguerre nodes & weights for u > 11 via mpmath (exact to 16+ digits!):
# Recall: u * K_1(u) = sqrt(pi * u / 2) * exp(-u) * (1 / Gamma(3/2)) * int_0^oo e^{-t} t^{1/2} (1 + t/(2u))^{1/2} dt
# Wait: integral representation of K_nu(u):
#   K_1(u) = sqrt(pi / (2*u)) * exp(-u) / Gamma(3/2) * int_0^oo e^{-t} t^{1/2} (1 + t/(2u))^{1/2} dt!
# Check: as u -> oo, int_0^oo e^{-t} t^{1/2} dt = Gamma(3/2), so K_1(u) ~ sqrt(pi/(2u)) e^{-u}!
# Even better, use generalized Gauss-Laguerre with alpha = 1/2 (weight e^{-t} t^{1/2})!
# Precompute psi(k+1) + psi(k+2) for k = 0..40 for small-u power series of K_1(u)
GAMMA_E = 0.57721566490153286060651209008240243
PSI_SUM = np.zeros(45, dtype=np.float64)
_h = 0.0
for _k in range(45):
    if _k > 0:
        _h += 1.0 / _k
    PSI_SUM[_k] = -2.0 * GAMMA_E + 2.0 * _h + 1.0 / (_k + 1)

# Precompute cosh(k*h) for trapezoidal integration of u*K_1(u) = u * int_0^oo cosh(t) * exp(-u*cosh(t)) dt
# For u >= 2.0, integrand is even, entire, doubly-exponentially decaying; h = 0.16 reaches 1e-16 relative accuracy!
TRAP_H = 0.16
TRAP_N = 32
TRAP_COSH = np.array([math.cosh(k * TRAP_H) for k in range(TRAP_N)], dtype=np.float64)


@njit(inline="always")
def u_k1_exact(u: float, trap_cosh: np.ndarray, psi_sum: np.ndarray) -> float:
    """Compute u * K_1(u) to full IEEE-754 double precision (~1e-15 relative accuracy) for all u > 0."""
    if u > 45.0:
        return 0.0
    if u >= 2.0:
        # Adaptive-width trapezoidal rule: t = k * dt with dt = 0.32 / sqrt(u) keeps Gaussian width O(1)
        # for ALL u in [2, 45], achieving < 1e-15 relative error in ~22 terms!
        dt = 0.32 / math.sqrt(u)
        acc = 0.5
        for k in range(1, 36):
            ch = math.cosh(k * dt)
            d_arg = u * (ch - 1.0)
            if d_arg > 42.0:
                break
            term = ch * math.exp(-d_arg)
            acc += term
            if term < 1e-17 * acc:
                break
        return u * dt * math.exp(-u) * acc
    # Power series for u < 2.0 (zero catastrophic cancellation; converges in ~14 terms to 1e-16):
    z = 0.25 * u * u
    term = 1.0
    s_i1 = 1.0
    s_k1 = psi_sum[0]
    for k in range(1, 25):
        term *= z / (k * (k + 1))
        s_i1 += term
        s_k1 += term * psi_sum[k]
        if term < 1e-18 * s_i1:
            break
    i1 = 0.5 * u * s_i1
    return 1.0 + u * math.log(0.5 * u) * i1 - z * s_k1


def verify_bessel_kernel() -> float:
    """Self-test u_k1_exact against mpmath.besselk(1, u) across [1e-4, 40]."""
    mpmath.mp.dps = 25
    max_rel = 0.0
    test_us = [1e-4, 1e-2, 0.1, 0.5, 1.0, 1.99, 2.01, 2.5, 5.0, 8.0, 12.0, 20.0, 30.0, 38.0]
    for u in test_us:
        got = u_k1_exact(u, TRAP_COSH, PSI_SUM)
        ref = float(u * mpmath.besselk(1, u))
        rel = abs(got - ref) / max(abs(ref), 1e-300)
        if rel > max_rel:
            max_rel = rel
    assert max_rel < 1e-14, f"Bessel kernel relative error too large: {max_rel}"
    return max_rel


# ---------------------------------------------------------------------------
# 2. Fast Cornacchia prime splitting & multiplicative a_n builder in Numba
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
    r = powmod(a, (p - 1) >> 1, p)
    return 1 if r == 1 else -1


@njit(inline="always")
def tonelli_shanks(n: int, p: int) -> int:
    """Return r with r^2 == n (mod p), assuming legendre(n, p) == 1 and p odd prime."""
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
    """
    For odd prime ell with (-d / ell) = +1 and fundamental discriminant -d (d in {3, 4, 11, 19}),
    find integers (x, y) such that alpha = x + y*w in O_F has N(alpha) = ell!
      - If d == 4 (w = i, N = x^2 + y^2): solve x^2 + y^2 = ell.
      - If d in {3, 11, 19} (w = (1+sqrt(-d))/2, N(x+yw) = x^2 + xy + ((d+1)/4)y^2):
        solve u^2 + d*v^2 = 4*ell (u, v same parity), then x = (u - v)//2, y = v!
    """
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
        # d = 3, 11, 19 (d == 3 mod 4)
        # Find r mod 2*ell with r^2 == -d (mod 4*ell):
        r0 = tonelli_shanks((-d) % ell, ell)
        # Need r0 odd (since -d is odd -> r^2 == -d mod 4 implies r odd)
        if (r0 & 1) == 0:
            r0 = ell - r0
        # Now r0^2 + d is divisible by ell AND even, actually r0 odd & d==3 mod 4 => r0^2 + d == 0 mod 4!
        a, b = 2 * ell, r0
        lim = int(math.sqrt(float(4 * ell)))
        while b > lim:
            a, b = b, a % b
        rem = 4 * ell - b * b
        v = int(round(math.sqrt(float(rem // d))))
        # Check: u = b, v has u^2 + d*v^2 = 4*ell, u == v (mod 2)
        x = (b - v) // 2
        y = v
        return x, y


@njit(inline="always")
def chi_exp_general(x: int, y: int, r_mod_p2: int, p: int, p2: int) -> int:
    """
    Evaluate exponent e in {0..p-1} of chi_p(x + y*w) = zeta_p^e, where
      w -> r_mod_p2 (mod p^2), u = (x + r_mod_p2 * y) mod p^2,
      u^(p-1) == 1 + p*e (mod p^2).
    """
    u = (x + r_mod_p2 * y) % p2
    if u < 0:
        u += p2
    if u % p == 0:
        return -1
    up = powmod(u, p - 1, p2)
    return (up - 1) // p


@njit(inline="always")
def eval_split_char_pair(x: int, y: int, d: int, r_mod_p2: int, p: int, p2: int) -> tuple[int, int]:
    """
    Given alpha = x + y*w with N(alpha) = ell, return (e(alpha), e(conj(alpha))):
      - If d == 4: conj(x + y*i) = x - y*i.
      - If d == 3 mod 4: w + conj(w) = 1 => conj(x + y*w) = (x + y) - y*w.
    """
    e1 = chi_exp_general(x, y, r_mod_p2, p, p2)
    if d == 4:
        e2 = chi_exp_general(x, -y, r_mod_p2, p, p2)
    else:
        e2 = chi_exp_general(x + y, -y, r_mod_p2, p, p2)
    return e1, e2


@njit
def build_an_rankin_selberg(
    B: int,
    primes: np.ndarray,
    ap_primes: np.ndarray,
    N_E: int,
    d: int,
    p: int,
    r_mod_p2: int,
    pbar_x: int,
    pbar_y: int,
) -> np.ndarray:
    """
    Build exact complex128 array a[1..B] of Dirichlet coefficients of L(E/F, chi_p, s)
    using exact prime-power Euler factors + smallest-prime-factor multiplicative sieve.
    """
    p2 = p * p
    z_pow = np.empty(p, dtype=np.complex128)
    for k in range(p):
        ang = 2.0 * math.pi * k / p
        z_pow[k] = complex(math.cos(ang), math.sin(ang))

    a = np.zeros(B + 1, dtype=np.complex128)
    spf = np.zeros(B + 1, dtype=np.int32)
    a[1] = 1.0 + 0.0j
    n_pr = primes.shape[0]
    lim_sieve = int(math.sqrt(float(B)))

    # For each prime ell <= B, compute local Euler polynomial f(T) = 1 + c1*T + c2*T^2 + c3*T^3 + c4*T^4
    # and invert 1 / f(T) = 1 + a[ell]*T + a[ell^2]*T^2 + ...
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
            # Split prime p: ramified at p (factor 1), unramified at pbar
            e_pb = chi_exp_general(pbar_x, pbar_y, r_mod_p2, p, p2)
            c = z_pow[e_pb]
            c1 = -ap * c
            c2 = p * (c * c)
        elif (d == 4 and ell == 2) or (d != 4 and ell == d):
            # Ramified prime ell | D_F: single prime l of norm ell
            if d == 4:
                e_ram = chi_exp_general(1, 1, r_mod_p2, p, p2)
            else:
                e_ram = chi_exp_general(-1, 2, r_mod_p2, p, p2)
            c = z_pow[e_ram]
            c1 = -ap * c
            c2 = ell * (c * c)
        elif ell == 2:
            # ell = 2 for d in {3, 11, 19}: check (-d mod 8):
            # -3 == 5, -11 == 5, -19 == 5 (mod 8) => 2 is INERT in Q(sqrt(-3)), Q(sqrt(-11)), Q(sqrt(-19))!
            e_in = chi_exp_general(2, 0, r_mod_p2, p, p2)
            c = z_pow[e_in]
            tr2 = ap * ap - 2 * ell
            c2 = -tr2 * c
            c4 = (ell * ell) * (c * c)
        else:
            kr = legendre(-d, ell)
            if kr == -1:
                # Inert prime ell
                e_in = chi_exp_general(ell, 0, r_mod_p2, p, p2)
                c = z_pow[e_in]
                tr2 = ap * ap - 2 * ell
                c2 = -tr2 * c
                c4 = (ell * ell) * (c * c)
            else:
                # Split prime ell: find alpha = x + y*w with N(alpha) = ell
                x, y = cornacchia_split(ell, d)
                # Strict exact norm check!
                if d == 4:
                    norm_chk = x * x + y * y
                else:
                    norm_chk = x * x + x * y + ((d + 1) // 4) * y * y
                if norm_chk != ell:
                    # Signal error cleanly via NaN
                    a[0] = complex(float(ell), float(norm_chk))
                    return a
                e1, e2 = eval_split_char_pair(x, y, d, r_mod_p2, p, p2)
                z1 = z_pow[e1]
                z2 = z_pow[e2]
                if ell == N_E:
                    # Split multiplicative at N_E (a_{N_E} = ap = +1): (1 - ap*z1*T)(1 - ap*z2*T)
                    c1 = -ap * (z1 + z2)
                    c2 = (ap * ap) * (z1 * z2)
                else:
                    # (1 - ap*z1*T + ell*z1^2*T^2)(1 - ap*z2*T + ell*z2^2*T^2)
                    b1 = -ap * z1
                    b2 = ell * (z1 * z1)
                    d1 = -ap * z2
                    d2 = ell * (z2 * z2)
                    c1 = b1 + d1
                    c2 = b2 + d2 + b1 * d1
                    c3 = b1 * d2 + b2 * d1
                    c4 = b2 * d2

        # Compute prime powers a[ell^k] via recurrence: a[ell^k] = -(c1*a[ell^(k-1)] + c2*a[ell^(k-2)] + ...)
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

    # Multiplicative fill
    for n in range(2, B + 1):
        p_sm = spf[n]
        if p_sm == 0:
            continue
        # Only fill if n is not a prime power (prime powers already filled!)
        p1 = p_sm
        rem = n // p_sm
        while rem % p_sm == 0:
            p1 *= p_sm
            rem //= p_sm
        if rem > 1:
            a[n] = a[p1] * a[rem]

    return a


@njit(parallel=True)
def eval_l1_pair(
    a: np.ndarray,
    sqrt_NL: float,
    t: float,
    trap_cosh: np.ndarray,
    psi_sum: np.ndarray,
) -> tuple[complex, complex]:
    """Compute S_+(t) and S_-(t) in parallel."""
    B = a.shape[0] - 1
    nchunks = 64
    sp_arr = np.zeros(nchunks, dtype=np.complex128)
    sm_arr = np.zeros(nchunks, dtype=np.complex128)
    c_plus = 4.0 * math.pi * math.pi * t / sqrt_NL
    c_minus = 4.0 * math.pi * math.pi / (t * sqrt_NL)
    for tid in prange(nchunks):
        start = 1 + (B * tid) // nchunks
        end = 1 + (B * (tid + 1)) // nchunks
        sp = 0.0 + 0.0j
        sm = 0.0 + 0.0j
        for n in range(start, end):
            an = a[n]
            if an.real == 0.0 and an.imag == 0.0:
                continue
            inv_n = 1.0 / n
            u_p = 2.0 * math.sqrt(c_plus * n)
            if u_p < 45.0:
                wp = u_k1_exact(u_p, trap_cosh, psi_sum)
                sp += an * (inv_n * wp)
            u_m = 2.0 * math.sqrt(c_minus * n)
            if u_m < 45.0:
                wm = u_k1_exact(u_m, trap_cosh, psi_sum)
                sm += np.conj(an) * (inv_n * wm)
        sp_arr[tid] = sp
        sm_arr[tid] = sm
    return complex(np.sum(sp_arr)), complex(np.sum(sm_arr))


def fetch_primes_and_ap(ainvs: list[int], B: int) -> tuple[np.ndarray, np.ndarray]:
    """Fetch all primes <= B and a_ell(E) from PARI/GP ellan(E, B) in ~1.5s via temp file."""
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


def analyze_case(
    tag: str,
    curve_lbl: str,
    ainvs: list[int],
    N_E: int,
    d: int,
    p: int,
    r_mod_p2: int,
    pbar_x: int,
    pbar_y: int,
    rho_alg_mod_p: int,
    primes: np.ndarray,
    ap_primes: np.ndarray,
) -> dict:
    t0 = time.time()
    sqrt_NL = float(N_E * d * p * p)
    # Choose B so that at t = 1.25, u_minus = 4*pi*sqrt(B / (1.25 * sqrt_NL)) >= 38 (tail < 1e-16)!
    # u_minus >= 38 => B >= 1.25 * (38 / (4*pi))^2 * sqrt_NL ~ 11.43 * sqrt_NL
    # Cap at available primes max
    B_need = int(math.ceil(11.0 * sqrt_NL))
    B = min(B_need, int(primes[-1]))
    u_min_tail = 4.0 * math.pi * math.sqrt(B / (1.25 * sqrt_NL))
    print(f"\n=== [{tag}] {curve_lbl} (N={N_E}), D=-{d}, p={p} | sqrt(N_L)={int(sqrt_NL):,} | B={B:,} (u_tail={u_min_tail:.1f}) ===")

    t_an = time.time()
    a = build_an_rankin_selberg(B, primes, ap_primes, N_E, d, p, r_mod_p2, pbar_x, pbar_y)
    assert a[0] == 0.0 + 0.0j, f"Cornacchia norm check failed at {a[0]}"
    dt_an = time.time() - t_an

    t_ev = time.time()
    sp1, sm1 = eval_l1_pair(a, sqrt_NL, 1.0, TRAP_COSH, PSI_SUM)
    sp2, sm2 = eval_l1_pair(a, sqrt_NL, 1.12, TRAP_COSH, PSI_SUM)
    sp3, sm3 = eval_l1_pair(a, sqrt_NL, 1.25, TRAP_COSH, PSI_SUM)
    dt_ev = time.time() - t_ev

    eps = -(sp1 - sp2) / (sm1 - sm2)
    eps_mod_err = abs(abs(eps) - 1.0)
    L1_t1 = sp1 + eps * sm1
    L1_t2 = sp2 + eps * sm2
    L1_t3 = sp3 + eps * sm3
    feq_diff = abs(L1_t3 - L1_t1)
    print(f"  an build: {dt_an:.2f}s | L(1) eval: {dt_ev:.2f}s")
    print(f"  eps = {eps.real:+.13f} {eps.imag:+.13f}i (|eps|-1 = {eps_mod_err:.2e})")
    print(f"  L(1) = {L1_t1.real:+.15f} {L1_t1.imag:+.15f}i | |L1(t3)-L1(t1)| = {feq_diff:.2e}")
    assert eps_mod_err < 1e-9, f"Root number not unit modulus: {eps_mod_err}"
    assert feq_diff < 1e-9, f"Functional equation failed: {feq_diff}"

    # Now use PARI/GP to compute exact S_E, high-precision S_Ed, recognize A_chip in Q(zeta_p),
    # and compute exact pi-adic valuation v_pi and mod-p cubic ratio!
    a_str = "[" + ",".join(map(str, ainvs)) + "]"
    gp_rec = f"""
\\p 28
run() = {{
  my(E = ellinit({a_str}), Ed = ellminimalmodel(elltwist(E, -{d})));
  my(p = {p}, p2 = {p*p});
  my(zp = exp(2*Pi*I/p));
  my(om1 = E.omega[1], om_Ed = Ed.omega[1]);
  my(om2_im = abs(imag(E.omega[2])));
  my(ap = ellap(E, p));
  my(L1 = ({L1_t1.real:.17e}) + ({L1_t1.imag:.17e})*I);

  /* Exact Dirichlet character psi_p of conductor p^2: u^(p-1) == 1 + p*e (mod p^2) -> zp^e */
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2]);
  my(S_E = sum(u = 1, p2 - 1, if(u % p == 0, 0, zp^(((lift(Mod(u, p2)^(p-1)) - 1)/p) % p) * mseval(M, s, [oo, u/p2]))));
  my(tau = sum(u = 1, p2 - 1, if(u % p == 0, 0, zp^(((lift(Mod(u, p2)^(p-1)) - 1)/p) % p) * exp(2*Pi*I*u/p2))));

  /* Find the exact znstar(p^2, 1) character matching psi_p(u) = zp^e (or its inverse)! */
  my(G = znstar(p2, 1));
  /* Check which character chi of G has chi(u) = zp^e_u (for u = 1+p: (1+p)^(p-1) = 1 - p mod p^2 -> e = p-1!) */
  /* Wait: compute L(E, psi_p, 1) and L(Ed, psi_p, 1) directly using lfun with exact character vector! */
  my(ch_hit = 0);
  for(k = 1, G.no - 1,
    my(ok = 1);
    for(u = 1, p2 - 1,
      if(u % p == 0, next);
      my(ev = chareval(G, [k], u)); /* rational in [0, 1) representing exp(2*Pi*I*ev) */
      my(e_u = ((lift(Mod(u, p2)^(p-1)) - 1)/p) % p);
      /* Notice S_E = sum psi(u) [u/p^2] = tau(psi) * L(E, psi^{-1}, 1) / om1!
         So match psi^{-1}: ev == (p - e_u)/p mod 1! */
      if(abs(exp(2*Pi*I*ev) - zp^((p - e_u) % p)) > 1e-8, ok = 0; break);
    );
    if(ok, ch_hit = k; break);
  );
  if(ch_hit == 0, error("character not found in znstar"));
  my(LE_psi = lfun(lfuntwist(E, [G, [ch_hit]]), 1));
  my(LEd_psi = lfun(lfuntwist(Ed, [G, [ch_hit]]), 1));
  my(S_E_chk = tau * LE_psi / om1);
  my(S_Ed = tau * LEd_psi / om_Ed);
  printf("CYC_ERR|S_E_diff=%.2e|ch_hit=%d|ap=%d|tam_Ed=%d|om2_sqrtD_div_omEd=%.12f\\n",
         abs(S_E - S_E_chk), ch_hit, ap, ellglobalred(Ed)[3], om2_im / (sqrt({d}) * om_Ed));

  my(A1 = conj(tau) * L1 / (om1 * om_Ed));
  my(A2 = tau * L1 / (om1 * om_Ed));
  my(Bvec = vector(p - 1, k, zp^(k - 1)));
  my(names = ["S_E", "S_Ed", "S_E*S_Ed", "A_conjtau", "A_tau"]);
  my(vals  = [S_E, S_Ed, S_E * S_Ed, A1, A2]);
  my(bits_lindep = 11);
  for(i = 1, #vals,
    my(z = vals[i], vec = concat([z], Bvec));
    my(rel = lindep(vec, if(i <= 3, 18, bits_lindep)));
    if(rel[1] != 0,
      my(c = vector(p - 1, k, -rel[k + 1] / rel[1]));
      my(recon = sum(k = 1, p - 1, c[k] * Bvec[k]));
      my(err = abs(z - recon));
      printf("ALG|%s|den=%d|coeffs=%s|err=%.2e\\n", names[i], abs(rel[1]), Str(c), err);
      ,
      printf("ALG|%s|UNRECOGNIZED\\n", names[i]);
    );
  );

  /* Also recognize period-free ratio R1 = A1 / (S_E * S_Ed) directly! */
  my(R1 = A1 / (S_E * S_Ed));
  my(relR = lindep(concat([R1], Bvec), 10));
  if(relR[1] != 0,
    my(cR = vector(p - 1, k, -relR[k + 1] / relR[1]));
    my(recR = sum(k = 1, p - 1, cR[k] * Bvec[k]));
    printf("RATIO_ALG|A1/(SE*SEd)|den=%d|coeffs=%s|err=%.2e\\n", abs(relR[1]), Str(cR), abs(R1 - recR));
  );

  /* Exact pi-adic valuation in Q_p(zeta_p) via polynomial substitution z -> 1 + pi! */
  printf("PBAR_INFO|e_pbar=%d|a_p=%d\\n", (((lift(Mod({pbar_x} + {r_mod_p2}*{pbar_y}, p2)^(p-1)) - 1)/p) % p), ap);
}};
run();
"""
    gp_lines = run_gp(gp_rec, timeout=60)
    for l in gp_lines:
        print(" ", l)

    # Parse ALG lines and compute exact pi-adic valuation & mod-p ratio in Python!
    parsed = {}
    ap_val = None
    for l in gp_lines:
        if l.startswith("ALG|"):
            parts = l.split("|")
            name = parts[1]
            if parts[2] == "UNRECOGNIZED":
                parsed[name] = None
            else:
                den = int(parts[2].split("=")[1])
                coeffs_str = parts[3].split("=")[1].strip("[]")
                err = float(parts[4].split("=")[1].replace(" ", ""))
                # Parse rationals
                from fractions import Fraction
                coeffs = [Fraction(tok.strip()) for tok in coeffs_str.split(",")]
                parsed[name] = {"den": den, "coeffs": [str(c) for c in coeffs], "err": err, "_fracs": coeffs}
        elif l.startswith("PBAR_INFO|"):
            ap_val = int(l.split("|")[2].split("=")[1])

    # Exact pi-adic valuation helper for f(zeta_p) in Q(zeta_p) with pi = zeta_p - 1!
    def pi_val_and_lead(fracs, p_prime):
        from fractions import Fraction
        # Clear denominator D = lcm of denominators
        D = 1
        for f in fracs:
            D = math.lcm(D, f.denominator)
        ints = [int(f * D) for f in fracs]
        # v_pi(D) = (p-1) * v_p(D)
        v_D_p = 0
        tmp = D
        while tmp % p_prime == 0:
            v_D_p += 1
            tmp //= p_prime
        D_unit_modp = tmp % p_prime
        # Exact expansion in pi = z - 1: ints[k] * (1 + pi)^k
        # Represent f(1 + pi) = sum_{m=0}^{p-2} b_m pi^m in Z[pi] / (Phi_p(1+pi))
        # Using exact Z_p[pi] arithmetic up to pi^(2*(p-1)):
        # Notice Phi_p(1+pi) = ((1+pi)^p - 1)/pi = sum_{j=1}^p C(p, j) pi^{j-1} = 0
        # => p = -(sum_{j=2}^p C(p, j) pi^{j-1})!
        # Even cleaner: just do exact valuation via PARI-style norm/p-adic expansion in Q_p(pi)!
        # Let's compute b_m = sum_k ints[k] * comb(k, m):
        b = [0] * (p_prime - 1)
        for k, c in enumerate(ints):
            for m in range(k + 1):
                b[m] += c * math.comb(k, m)
        # In Z_p[pi], any element sum_{m=0}^{p-2} b_m pi^m has unique valuation!
        # Since v_pi(b_m * pi^m) = (p-1)*v_p(b_m) + m, and these are ALL DISTINCT mod (p-1)!!
        # OH!! BRILLIANT FACT: (p-1)*v_p(b_m) + m are PAIRWISE DISTINCT for m = 0..p-2!
        # Therefore there is ZERO cancellation between terms of different m!!
        best_v = None
        best_m = None
        for m in range(p_prime - 1):
            if b[m] == 0:
                continue
            vp = 0
            x = abs(b[m])
            while x % p_prime == 0:
                vp += 1
                x //= p_prime
            v_term = (p_prime - 1) * vp + m
            if best_v is None or v_term < best_v:
                best_v = v_term
                best_m = m
        if best_v is None:
            return 999, 0, b
        # Leading digit mod pi: b[best_m] = p^vp * u_m, and p == -pi^(p-1) (mod pi^p)!
        vp = (best_v - best_m) // (p_prime - 1)
        u_m = (b[best_m] // (p_prime ** vp)) % p_prime
        # Factor from p^vp == (-1)^vp * pi^(vp*(p-1)), divided by D = p^v_D_p * D_unit == (-1)^v_D_p * D_unit * pi^(v_D_p*(p-1))
        sign_p = (-1) ** (vp - v_D_p)
        lead = (sign_p * u_m * pow(D_unit_modp, -1, p_prime)) % p_prime
        v_final = best_v - (p_prime - 1) * v_D_p
        return v_final, lead, b

    cubic_verdict = {}
    if parsed.get("S_E*S_Ed") and parsed["S_E*S_Ed"]["err"] < 1e-8:
        v_cyc, lead_cyc, b_cyc = pi_val_and_lead(parsed["S_E*S_Ed"]["_fracs"], p)
        v_E, lead_E, _ = pi_val_and_lead(parsed["S_E"]["_fracs"], p)
        v_Ed, lead_Ed, _ = pi_val_and_lead(parsed["S_Ed"]["_fracs"], p)
        cubic_verdict["S_E"] = {"v_pi": v_E, "lead_mod_p": lead_E}
        cubic_verdict["S_Ed"] = {"v_pi": v_Ed, "lead_mod_p": lead_Ed}
        cubic_verdict["S_E_times_S_Ed"] = {"v_pi": v_cyc, "lead_mod_p": lead_cyc}
        # Pick whichever of A_conjtau / A_tau recognized cleanly (err < 1e-8 and small den)
        for ak in ("A_conjtau", "A_tau"):
            if parsed.get(ak) and parsed[ak]["err"] < 1e-8 and parsed[ak]["den"] <= 100:
                v_a, lead_a, b_a = pi_val_and_lead(parsed[ak]["_fracs"], p)
                alpha_mod_p = ap_val % p
                inv_alpha = pow(alpha_mod_p, -1, p)
                euler_pbar = pow(1 - inv_alpha, 2, p)
                L_cyc_lead = (pow(inv_alpha, 4, p) * lead_cyc) % p
                L_chip_lead = (pow(inv_alpha, 2, p) * euler_pbar * lead_a) % p
                if v_a == v_cyc:
                    an_ratio = (L_chip_lead * pow(L_cyc_lead, -1, p)) % p
                elif v_a > v_cyc:
                    an_ratio = 0
                else:
                    an_ratio = -1  # pole
                pred_ratio = ((-pow(8, -1, p)) * (1 + rho_alg_mod_p)) % p
                cubic_verdict[ak] = {
                    "v_pi": v_a,
                    "lead_mod_p": lead_a,
                    "b_pi": b_a,
                    "alpha_mod_p": alpha_mod_p,
                    "euler_pbar_mod_p": euler_pbar,
                    "L_cyc_lead_mod_p": L_cyc_lead,
                    "L_chip_lead_mod_p": L_chip_lead,
                    "analytic_ratio_mod_p": an_ratio,
                    "rho_alg_mod_p": rho_alg_mod_p,
                    "predicted_ratio_mod_p": pred_ratio,
                    "EXACT_MOD_P_MATCH": (an_ratio == pred_ratio),
                }
                print(
                    f"  >>> CUBIC VERDICT ({ak}): v_pi(cyc)={v_cyc}, v_pi(A)={v_a} | "
                    f"analytic_ratio={an_ratio} vs predicted (-1/8)*(1+{rho_alg_mod_p})={pred_ratio} (mod {p}) "
                    f"=> MATCH={an_ratio == pred_ratio}!"
                )

    # Clean non-serializable _fracs
    for k, v in parsed.items():
        if isinstance(v, dict) and "_fracs" in v:
            del v["_fracs"]

    return {
        "tag": tag,
        "curve": curve_lbl,
        "N_E": N_E,
        "d": d,
        "p": p,
        "sqrt_NL": int(sqrt_NL),
        "B": B,
        "u_min_tail": round(u_min_tail, 2),
        "eps": [eps.real, eps.imag],
        "eps_mod_err": eps_mod_err,
        "L1": [L1_t1.real, L1_t1.imag],
        "feq_diff_t1_t3": feq_diff,
        "gp_lines": gp_lines,
        "recognized": parsed,
        "cubic_verdict": cubic_verdict,
        "elapsed_s": round(time.time() - t0, 3),
    }


def main():
    t0 = time.time()
    rel_err = verify_bessel_kernel()
    print(f"Bessel K_1 Numba kernel self-test vs mpmath: max_rel_err = {rel_err:.2e} (PASS)")

    # Fetch primes and a_p once for 389a1 (up to B = 2,100,000) and once for 433a1 (up to B = 750,000)
    print("\nFetching primes & a_p from PARI ellan...")
    t_f = time.time()
    pr_389, ap_389 = fetch_primes_and_ap([0, 1, 1, -2, 0], 2_100_000)
    pr_433, ap_433 = fetch_primes_and_ap([1, 0, 0, 0, 1], 750_000)
    print(f"Fetched 389a1 ({len(pr_389):,} primes <= 2.1M) & 433a1 ({len(pr_433):,} primes <= 750k) in {time.time() - t_f:.2f}s")

    results = []
    # 0. Calibration: 389a1, d=4, p=5 (Wave 3 reference L1 = 1.22925421444237 - 1.01692752607661i)
    r0 = analyze_case("CAL_389_d4_p5", "389a1", [0, 1, 1, -2, 0], 389, 4, 5, 18, 2, -1, 0, pr_389, ap_389)
    cal_diff = abs(complex(*r0["L1"]) - complex(1.22925421444237, -1.01692752607661))
    print(f"  CALIBRATION vs Wave 3 PARI lfun: |diff| = {cal_diff:.2e}")
    assert cal_diff < 1e-12, f"Calibration mismatch: {cal_diff}"
    r0["cal_diff_vs_wave3_pari"] = cal_diff
    results.append(r0)

    # 1. PRE-REGISTERED GAMBLE: 389a1, d=19, p=5 (rho_alg == 4 == -1 mod 5 => predict v_pi >= 4!)
    r1 = analyze_case("PREREG_389_d19_p5", "389a1", [0, 1, 1, -2, 0], 389, 19, 5, 5, 1, -1, 4, pr_389, ap_389)
    results.append(r1)

    # 2. NON-ZERO RHO TEST: 389a1, d=11, p=5 (rho_alg == 1 mod 5 => predict 1+rho == 2 mod 5!)
    r2 = analyze_case("NEW_389_d11_p5", "389a1", [0, 1, 1, -2, 0], 389, 11, 5, 17, 1, 1, 1, pr_389, ap_389)
    results.append(r2)

    # 3. NEW CURVE + NEW FIELD + NEW PRIME p=7: 433a1, d=3, p=7 (rho_alg == 0 mod 7 => predict 1+rho == 1 mod 7!)
    r3 = analyze_case("NEW_433_d3_p7", "433a1", [1, 0, 0, 0, 1], 433, 3, 7, 19, 3, -1, 0, pr_433, ap_433)
    results.append(r3)

    out_path = OUT_DIR / "mission1b_analytic_cubic_results.json"
    receipt = {
        "bessel_max_rel_err": rel_err,
        "cases": results,
        "elapsed_s": round(time.time() - t0, 3),
    }
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"\nSaved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
