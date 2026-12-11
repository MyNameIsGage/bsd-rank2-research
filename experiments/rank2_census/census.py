#!/usr/bin/env python3
"""
Generalized Section 6 p-adic regulator census for non-CM rank-2 elliptic curves
in arbitrary integral minimal Weierstrass form y^2 + a1*xy + a3*y = x^3 + a2*x^2 + a4*x + a6.

Mathematical formulas (good ordinary primes q >= 5):
  1. Complete the square Y = y + (a1*x + a3)/2:
       Y^2 = g(x) = x^3 + (b2/4)*x^2 + (b4/2)*x + (b6/4),
       omega = dx/(2y + a1*x + a3) = dx/(2Y),  eta = x*omega.
  2. Cartier on (omega, eta) via reversed cubic h(X) = 1 + (b2/4)X + (b4/2)X^2 + (b6/4)X^3:
       A = [x^(q-1)] g(x)^((q-1)/2) === a_q (mod q),
       B = [x^(q-2)] g(x)^((q-1)/2) (mod q),
       s_2 = ellpadics2(E, q) === -B/A (mod q),
       E_2(E, omega) = b_2 - 12*s_2 === b_2 + 12*B/A (mod q).
  3. Completed-square formal parameter t_Y = -x/Y = -2x/(2y + a1*x + a3) (odd in z):
       omega = (1 + (b2/4) t_Y^2 + O(t_Y^4)) dt_Y,
       z = t_Y + (b2/12) t_Y^3 + O(t_Y^5),
       sigma_q(t_Y) / t_Y = 1 + ((2*b2 + E_2)/24) * t_Y^2 + O(t_Y^4)  in Z_q[[t_Y^2]],
       log_q(sigma_q(t_Y) / t_Y) === beta * t_Y^2 (mod q^4),  beta = (2*b2 + E_2)/24.
  4. Heights via k*P, k*Q, k*(P+Q) in E^0(Q) where k = lcm_l(c_l) clears all bad-prime
     component groups (k=2 for 446d1, k=1 for the other 5 curves).
     Handles q | psi_2(U) (U is 2-torsion mod q => 2*U in formal group) and q | d0(U)
     directly over Q without losing precision.
  5. Exact PARI/GP fallback for any prime with v_q(R_gamma) >= 1 or unresolved anomalous
     precision, certifying exact valuation and leading digits independently.
"""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import ctypes
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
C_SRC = HERE / "cartier_general.c"

DEFAULT_CLANG = str(
    Path.home()
    / "Documents/Codex/2026-11-27/g/work/leanenv/lean-4.36.0-windows/bin/clang.exe"
)
DEFAULT_GP = str(
    Path.home()
    / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
)

CURVES = {
    "389a1": {
        "conductor": 389,
        "model": [0, 1, 1, -2, 0],
        "basis": [[0, 0], [1, 0]],
        "tamagawa_lcm": 1,
        "bad_primes": [389],
    },
    "433a1": {
        "conductor": 433,
        "model": [1, 0, 0, 0, 1],
        "basis": [[0, 1], [-1, 1]],
        "tamagawa_lcm": 1,
        "bad_primes": [433],
    },
    "446d1": {
        "conductor": 446,
        "model": [1, -1, 0, -4, 4],
        "basis": [[2, 0], [1, 0]],
        "tamagawa_lcm": 2,
        "bad_primes": [2, 223],
    },
    "563a1": {
        "conductor": 563,
        "model": [1, 1, 1, -15, 16],
        "basis": [[2, -2], [4, 4]],
        "tamagawa_lcm": 1,
        "bad_primes": [563],
    },
    "571b1": {
        "conductor": 571,
        "model": [0, 1, 1, -4, 2],
        "basis": [[1, 0], [0, 1]],
        "tamagawa_lcm": 1,
        "bad_primes": [571],
    },
    "643a1": {
        "conductor": 643,
        "model": [1, 0, 0, -4, 3],
        "basis": [[1, 0], [2, 1]],
        "tamagawa_lcm": 1,
        "bad_primes": [643],
    },
}

FIELDS = [
    "q",
    "a_q",
    "reduction",
    "cartier_A",
    "cartier_B",
    "E2_mod_q",
    "height_P",
    "height_Q",
    "height_PplusQ",
    "R_scaled",
    "scale_exponent",
    "modulus_exponent",
    "valuation",
]


def find_clang() -> str:
    return (
        os.environ.get("BSD_CC")
        or shutil.which("clang")
        or shutil.which("cc")
        or DEFAULT_CLANG
    )


def find_gp() -> str:
    return os.environ.get("BSD_GP") or DEFAULT_GP


def compile_cartier(work_dir: Path) -> tuple[ctypes.CDLL, str]:
    clang = find_clang()
    lib_path = work_dir / ("cartier_general.dll" if os.name == "nt" else "cartier_general.so")
    flags = ["-O3", "-shared"]
    if os.name == "nt":
        flags += [
            "--target=x86_64-w64-windows-gnu",
            "-ffreestanding",
            "-nostdlib",
            "-fuse-ld=lld",
            "-Wl,--entry,cartier_dll_main",
        ]
    else:
        flags += ["-fPIC"]
    subprocess.run([clang, *flags, str(C_SRC), "-o", str(lib_path)], check=True)
    version = subprocess.check_output([clang, "--version"], text=True).splitlines()[0]
    lib = ctypes.CDLL(str(lib_path))
    lib.cartier_batch.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_int),
        ctypes.c_int64,
        ctypes.c_int64,
        ctypes.c_int64,
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.cartier_batch.restype = None
    return lib, version


def sieve_primes(limit: int, start: int = 5) -> list[int]:
    if limit < start:
        return []
    sieve = bytearray([1]) * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytes((limit - i * i) // i + 1)
    return [p for p in range(start, limit + 1) if sieve[p]]


def model_invariants(model: list[int]) -> tuple[int, int, int, int]:
    a1, a2, a3, a4, a6 = model
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    return b2, b4, b6, b8


def ell_add_Q(model: list[int], P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    a1, a2, a3, a4, a6 = [Fraction(c) for c in model]
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if y1 + y2 + a1 * x1 + a3 == 0:
            return None
        lam = (3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1) / (2 * y1 + a1 * x1 + a3)
    else:
        lam = (y2 - y1) / (x2 - x1)
    x3 = lam * lam + a1 * lam - a2 - x1 - x2
    y3 = -(lam + a1) * x3 - (y1 - lam * x1) - a3
    return (x3, y3)


def ell_mul_Q(model: list[int], n: int, P):
    res = None
    cur = P
    k = n
    while k > 0:
        if k & 1:
            res = ell_add_Q(model, res, cur)
        cur = ell_add_Q(model, cur, cur)
        k >>= 1
    return res


def point_denom_d0(pt) -> int:
    x, y = pt
    d0 = math.isqrt(x.denominator)
    if d0 * d0 != x.denominator or d0 * d0 * d0 != y.denominator:
        raise ValueError(f"Non-standard denominator for point {pt}")
    return d0


def trace_from_cartier(p: int, A: int, b2: int, b4: int, b6: int) -> int:
    if p <= 13:
        inv2 = (p + 1) // 2
        inv4 = (inv2 * inv2) % p
        c2 = (b2 * inv4) % p
        c1 = (b4 * inv2) % p
        c0 = (b6 * inv4) % p
        exp = (p - 1) // 2
        s = 0
        for x in range(p):
            val = (x * x * x + c2 * x * x + c1 * x + c0) % p
            if val != 0:
                leg = pow(val, exp, p)
                s += 1 if leg == 1 else -1
        ap = -s
    else:
        ap = A - p if 2 * A > p else A
        if ap * ap > 4 * p:
            raise ArithmeticError(f"Hasse bound failed at p={p}: ap={ap}")
    if ap % p != A:
        raise ArithmeticError(f"Cartier trace mismatch at p={p}: A={A}, ap={ap}")
    return ap


def divpoly_coords(model: list[int], b_inv: tuple[int, int, int, int], x0: int, y0: int, n: int, modulus: int):
    """
    O(log n) division polynomials mod `modulus` for general model [a1, a2, a3, a4, a6].
    Returns (phi_n, Ynum_n, psi_n) mod `modulus` such that:
      x(n*U) = phi_n / psi_n^2,
      Y(n*U) = y(n*U) + (a1*x(n*U) + a3)/2 = Ynum_n / psi_n^3.
    Requires gcd(2*y0 + a1*x0 + a3, modulus) == 1.
    """
    a1, a2, a3, a4, a6 = model
    b2, b4, b6, b8 = b_inv
    b2m = b2 % modulus
    b4m = b4 % modulus
    b6m = b6 % modulus
    b8m = b8 % modulus

    p2 = (2 * y0 + a1 * x0 + a3) % modulus
    x2 = (x0 * x0) % modulus
    x3 = (x2 * x0) % modulus
    x4 = (x2 * x2) % modulus
    x5 = (x4 * x0) % modulus
    x6 = (x3 * x3) % modulus

    p3 = (3 * x4 + b2m * x3 + 3 * b4m * x2 + 3 * b6m * x0 + b8m) % modulus
    p4 = (
        p2
        * (
            2 * x6
            + b2m * x5
            + 5 * b4m * x4
            + 10 * b6m * x3
            + 10 * b8m * x2
            + (b2m * b8m - b4m * b6m) * x0
            + (b4m * b8m - b6m * b6m)
        )
    ) % modulus

    inv_p2 = pow(p2, -1, modulus)
    cache = {0: 0, 1: 1, 2: p2, 3: p3, 4: p4}

    def psi(j: int) -> int:
        v = cache.get(j)
        if v is not None:
            return v
        k = j >> 1
        if j & 1:
            pk = psi(k)
            pk1 = psi(k + 1)
            v = (psi(k + 2) * (pk * pk % modulus) * pk - psi(k - 1) * (pk1 * pk1 % modulus) * pk1) % modulus
        else:
            pm1 = psi(k - 1)
            pp1 = psi(k + 1)
            v = (
                psi(k)
                * inv_p2
                % modulus
                * ((psi(k + 2) * (pm1 * pm1 % modulus) - psi(k - 2) * (pp1 * pp1 % modulus)) % modulus)
            ) % modulus
        cache[j] = v
        return v

    d = psi(n)
    pm1 = psi(n - 1)
    pp1 = psi(n + 1)
    pm2 = psi(n - 2)
    pp2 = psi(n + 2)

    phi = (x0 * (d * d % modulus) - pp1 * pm1) % modulus
    num_2Y = ((pp2 * (pm1 * pm1 % modulus) - pm2 * (pp1 * pp1 % modulus)) % modulus) * inv_p2 % modulus
    inv2 = (modulus + 1) >> 1
    Ynum = (num_2Y * inv2) % modulus
    return phi, Ynum, d


def formal_point_height_nonanom(
    model: list[int],
    b_inv: tuple[int, int, int, int],
    pt_Q,
    p: int,
    n: int,
    beta_mod_p: int,
    verify_weierstrass: bool = False,
) -> int:
    """
    Compute SW-normalized height H_U = h_p(U) / log_p(1+p) mod p^2 for U = pt_Q in E^0(Q),
    at a nonanomalous good ordinary prime p >= 5 (p nmid n = p + 1 - a_p).
    """
    a1, a2, a3, a4, a6 = model
    b2, b4, b6, b8 = b_inv
    q = p * p
    modulus = p * q  # p^3
    d0 = point_denom_d0(pt_Q)

    # Edge case 1: p | d0 => U is already in E_hat(p Z_p), use m = 1 directly!
    if d0 % p == 0:
        A0 = pt_Q[0].numerator
        B0 = pt_Q[1].numerator
        num_2Y = (2 * B0 + a1 * A0 * d0 + a3 * (d0 ** 3)) % modulus
        inv2 = (modulus + 1) >> 1
        Ynum = (num_2Y * inv2) % modulus
        A_mod = A0 % modulus
        d_mod = d0 % modulus
        t_Y = (-A_mod * d_mod * pow(Ynum, -1, modulus)) % modulus
        unit = (-Ynum * pow(A_mod, -1, modulus)) % modulus
        v = pow(unit, p - 1, modulus) - 1
        raw_log = (v - v * v * inv2) * pow(p - 1, -1, modulus) % modulus
        value = (raw_log - beta_mod_p * t_Y * t_Y) % modulus
        if value % p != 0:
            raise ValueError(f"Nonprincipal logarithm at p={p}, pt={pt_Q}")
        log_gamma_over_p = (1 - p * ((q + 1) >> 1)) % q
        return 2 * (value // p) * pow(log_gamma_over_p, -1, q) % q

    x0 = (pt_Q[0].numerator * pow(pt_Q[0].denominator, -1, modulus)) % modulus
    y0 = (pt_Q[1].numerator * pow(pt_Q[1].denominator, -1, modulus)) % modulus
    psi2_mod_p = (2 * y0 + a1 * x0 + a3) % p

    # Edge case 2: p | psi_2(U) => 2*U is already in E_hat(p Z_p)!
    if psi2_mod_p == 0:
        pt2 = ell_mul_Q(model, 2, pt_Q)
        h2 = formal_point_height_nonanom(model, b_inv, pt2, p, n, beta_mod_p, verify_weierstrass)
        return (h2 * pow(4, -1, q)) % q

    # Generic case: p nmid d0 and p nmid psi_2(U)
    phi, Ynum, d = divpoly_coords(model, b_inv, x0, y0, n, modulus)
    if d % p != 0 or phi % p == 0 or Ynum % p == 0:
        raise ValueError(f"Unexpected coordinate valuations at p={p}, pt={pt_Q}")

    if verify_weierstrass:
        inv2 = (modulus + 1) >> 1
        inv4 = (inv2 * inv2) % modulus
        c2 = (b2 * inv4) % modulus
        c1 = (b4 * inv2) % modulus
        c0 = (b6 * inv4) % modulus
        d2 = (d * d) % modulus
        d4 = (d2 * d2) % modulus
        d6 = (d4 * d2) % modulus
        lhs = (Ynum * Ynum) % modulus
        rhs = (pow(phi, 3, modulus) + c2 * phi * phi * d2 + c1 * phi * d4 + c0 * d6) % modulus
        if (lhs - rhs) % modulus != 0:
            raise ValueError(f"Weighted Weierstrass equation failed at p={p}, pt={pt_Q}")

    t_Y = (-phi * d * pow(Ynum, -1, modulus)) % modulus
    # Global denominator D = d0^(n^2) * d, so D / t_Y = d0^(n^2) * (-Ynum / phi).
    d0_pow = 1 if d0 == 1 else pow(d0, n * n, modulus)
    unit = (d0_pow * (-Ynum) * pow(phi, -1, modulus)) % modulus
    inv2 = (modulus + 1) >> 1
    v = pow(unit, p - 1, modulus) - 1
    raw_log = (v - v * v * inv2) * pow(p - 1, -1, modulus) % modulus
    value = (raw_log - beta_mod_p * t_Y * t_Y) % modulus
    if value % p != 0:
        raise ValueError(f"Nonprincipal logarithm at p={p}, pt={pt_Q}")
    log_gamma_over_p = (1 - p * ((q + 1) >> 1)) % q
    height = 2 * (value // p) * pow(n * n * log_gamma_over_p, -1, q) % q

    # Built-in Fermat quotient check for first digit when d0 == 1
    if d0 == 1:
        fermat_q = (pow(phi % q, p - 1, q) - 1) // p
        if (n * n * height + fermat_q) % p != 0:
            raise ValueError(f"Fermat-quotient check failed at p={p}, pt={pt_Q}")

    return height


def formal_point_height_anom(
    model: list[int],
    b_inv: tuple[int, int, int, int],
    pt_Q,
    p: int,
    n: int,
    beta_mod_p2: int,
) -> int:
    """
    Compute p^2 * H_U = p^2 * (h_p(U) / log_p(1+p)) mod p^3 at an anomalous prime (p | n).
    Handles both n = p (a_p = 1) and n = 2*p (at p = 5 with a_5 = -4).
    """
    a1, a2, a3, a4, a6 = model
    k = p ** 3
    modulus = p * k  # p^4
    c = n // p
    if c * p != n or c % p == 0:
        raise ArithmeticError(f"Unexpected anomalous group order n={n} at p={p}")
    inv_c2 = pow(c * c, -1, k)
    d0 = point_denom_d0(pt_Q)
    inv2_m = (modulus + 1) >> 1
    inv3_m = pow(3, -1, modulus)
    inv_pm1 = pow(p - 1, -1, modulus)
    l_over_p = (1 - p * ((k + 1) >> 1) + p * p * pow(3, -1, k)) % k
    inv_l = pow(l_over_p, -1, k)

    # Edge case 1: p | d0 => U already in formal group (m = 1); scale result by p^2 mod p^3
    if d0 % p == 0:
        A0 = pt_Q[0].numerator
        B0 = pt_Q[1].numerator
        num_2Y = (2 * B0 + a1 * A0 * d0 + a3 * (d0 ** 3)) % modulus
        Ynum = (num_2Y * inv2_m) % modulus
        A_mod = A0 % modulus
        d_mod = d0 % modulus
        t_Y = (-A_mod * d_mod * pow(Ynum, -1, modulus)) % modulus
        unit = (-Ynum * pow(A_mod, -1, modulus)) % modulus
        v = pow(unit, p - 1, modulus) - 1
        raw_log = (v - v * v * inv2_m + pow(v, 3, modulus) * inv3_m) * inv_pm1 % modulus
        value = (raw_log - beta_mod_p2 * t_Y * t_Y) % modulus
        if value % p != 0 or t_Y % p != 0:
            raise ValueError(f"Anomalous formal point error at p={p}, pt={pt_Q}")
        h_unscaled = 2 * (value // p) * inv_l % k
        return (p * p * h_unscaled) % k

    x0 = (pt_Q[0].numerator * pow(pt_Q[0].denominator, -1, modulus)) % modulus
    y0 = (pt_Q[1].numerator * pow(pt_Q[1].denominator, -1, modulus)) % modulus
    psi2_mod_p = (2 * y0 + a1 * x0 + a3) % p

    # Edge case 2: p | psi_2(U) => 2*U in formal group
    if psi2_mod_p == 0:
        pt2 = ell_mul_Q(model, 2, pt_Q)
        h2_scaled = formal_point_height_anom(model, b_inv, pt2, p, n, beta_mod_p2)
        return (h2_scaled * pow(4, -1, k)) % k

    # Generic anomalous case: m = n = c * p
    phi, Ynum, d = divpoly_coords(model, b_inv, x0, y0, n, modulus)
    if d % p != 0 or phi % p == 0 or Ynum % p == 0:
        raise ValueError(f"Anomalous coordinate valuation error at p={p}, pt={pt_Q}")
    t_Y = (-phi * d * pow(Ynum, -1, modulus)) % modulus
    d0_pow = 1 if d0 == 1 else pow(d0, n * n, modulus)
    unit = (d0_pow * (-Ynum) * pow(phi, -1, modulus)) % modulus
    v = pow(unit, p - 1, modulus) - 1
    raw_log = (v - v * v * inv2_m + pow(v, 3, modulus) * inv3_m) * inv_pm1 % modulus
    value = (raw_log - beta_mod_p2 * t_Y * t_Y) % modulus
    if value % p != 0 or t_Y % p != 0:
        raise ValueError(f"Anomalous formal logarithm error at p={p}, pt={pt_Q}")
    return 2 * (value // p) * inv_l % k * inv_c2 % k


def compute_curve_prime(
    model: list[int],
    b_inv: tuple[int, int, int, int],
    u_pts: tuple,
    k_scale: int,
    bad_primes: set[int],
    p: int,
    A: int,
    B: int,
    verify_weierstrass: bool = False,
):
    b2, b4, b6, b8 = b_inv
    if p in bad_primes:
        return (
            {
                "q": p,
                "a_q": "",
                "reduction": "bad",
                "cartier_A": A,
                "cartier_B": B,
                "E2_mod_q": "",
                "height_P": "",
                "height_Q": "",
                "height_PplusQ": "",
                "R_scaled": "",
                "scale_exponent": "",
                "modulus_exponent": "",
                "valuation": "",
            },
            None,
            False,
        )

    ap = trace_from_cartier(p, A, b2, b4, b6)
    row = {
        "q": p,
        "a_q": ap,
        "cartier_A": A,
        "cartier_B": B,
    }
    if A == 0:
        row.update(
            reduction="supersingular",
            E2_mod_q="",
            height_P="",
            height_Q="",
            height_PplusQ="",
            R_scaled="",
            scale_exponent="",
            modulus_exponent="",
            valuation="",
        )
        return row, None, False

    e2 = (b2 + 12 * B * pow(A, -1, p)) % p
    row["E2_mod_q"] = e2
    n = p + 1 - ap

    if n % p != 0:
        q = p * p
        beta = ((2 * b2 + e2) * pow(24, -1, p)) % p
        inv_k2 = pow(k_scale * k_scale, -1, q)
        hs = [
            (formal_point_height_nonanom(model, b_inv, pt, p, n, beta, verify_weierstrass) * inv_k2) % q
            for pt in u_pts
        ]
        mixed = ((hs[2] - hs[0] - hs[1]) * ((q + 1) >> 1)) % q
        R = (hs[0] * hs[1] - mixed * mixed) % q
        if R == 0:
            v = ">=2"
            needs_pari = True
        elif R % p == 0:
            v = 1
            needs_pari = True
        else:
            v = 0
            needs_pari = False
        row.update(
            reduction="ordinary",
            height_P=hs[0],
            height_Q=hs[1],
            height_PplusQ=hs[2],
            R_scaled=R,
            scale_exponent=0,
            modulus_exponent=2,
            valuation=v,
        )
        return row, None, needs_pari

    # Anomalous prime: p | n (n = p, or n = 2*p at p = 5 with a_5 = -4)
    k_mod = p ** 3
    inv_k2 = pow(k_scale * k_scale, -1, k_mod)
    inv_24_p2 = pow(24, -1, p * p)
    beta0 = ((2 * b2 + e2) * inv_24_p2) % (p * p)
    beta1 = ((2 * b2 + e2 + p) * inv_24_p2) % (p * p)

    hs0 = [(formal_point_height_anom(model, b_inv, pt, p, n, beta0) * inv_k2) % k_mod for pt in u_pts]
    mixed0 = ((hs0[2] - hs0[0] - hs0[1]) * ((k_mod + 1) >> 1)) % k_mod
    det0 = (hs0[0] * hs0[1] - mixed0 * mixed0) % k_mod

    hs1 = [(formal_point_height_anom(model, b_inv, pt, p, n, beta1) * inv_k2) % k_mod for pt in u_pts]
    mixed1 = ((hs1[2] - hs1[0] - hs1[1]) * ((k_mod + 1) >> 1)) % k_mod
    det1 = (hs1[0] * hs1[1] - mixed1 * mixed1) % k_mod

    detail = {
        "q": p,
        "E2_mod_q": e2,
        "scaled_gram_at_lift_0": hs0,
        "scaled_gram_at_lift_1": hs1,
        "scaled_det_at_lift_0": det0,
        "scaled_det_at_lift_1": det1,
    }

    if det0 == det1 and det0 != 0 and all((x - y) % (p * p) == 0 for x, y in zip(hs0, hs1)):
        v_scaled = 0 if det0 % p else (1 if det0 % (p * p) else 2)
        val = v_scaled - 4
        row.update(
            reduction="anomalous",
            height_P="",
            height_Q="",
            height_PplusQ="",
            R_scaled=det0,
            scale_exponent=4,
            modulus_exponent=3,
            valuation=val,
        )
        return row, detail, (val >= 1)

    # Ambiguous anomalous prime -> defer to PARI canonical regulator!
    row.update(
        reduction="anomalous",
        height_P="",
        height_Q="",
        height_PplusQ="",
        R_scaled=det0,
        scale_exponent=4,
        modulus_exponent=3,
        valuation="needs_pari",
    )
    return row, detail, True


def pari_canonical_check(model: list[int], basis: list[list[int]], primes_list: list[int], gp_exe: str):
    """Run PARI ellpadicregulator + ellpadics2 for a list of primes to certify exact valuation & digits."""
    if not primes_list:
        return {}
    lines = [
        "default(parisizemax, 2000000000);",
        f"E = ellinit({model});",
        f"B = {basis};",
        """
ures(x,p,k)={
  if(padicprec(x,p)<k || valuation(x,p)<0, error("unresolved at ", p));
  lift(Mod(lift(x), p^k))
};
check_p(p)={
  my(n=4, R, v, k, s, e, b2=E.b2);
  while(1,
    R = ellpadicregulator(E, p, n, B) / log(1 + p + O(p^(n+8)))^2;
    v = valuation(R, p);
    k = padicprec(R, p) - v;
    if(k >= 2, break);
    n += 2;
    if(n > 14, error("inconclusive at ", p));
  );
  s = ellpadics2(E, p, 2);
  e = b2 - 12*s;
  print([p, v, ures(R/p^v, p, 2), padicprec(R, p), ures(e, p, 1)]);
};
""",
    ]
    for p in primes_list:
        lines.append(f"check_p({p});")
    lines.append("quit(0);")
    code = "\n".join(lines) + "\n"
    proc = subprocess.run(
        [gp_exe, "-fq", "-s", "128M"],
        input=code,
        text=True,
        capture_output=True,
    )
    if proc.returncode != 0 or any("***" in ln and "Warning:" not in ln for ln in proc.stderr.splitlines()):
        raise RuntimeError(f"PARI canonical failed:\nSTDOUT: {proc.stdout[-500:]}\nSTDERR: {proc.stderr[-800:]}")
    out = {}
    for ln in proc.stdout.splitlines():
        ln = ln.strip()
        if ln.startswith("["):
            p, v, lead_mod_p2, err, e2_mod_p = json.loads(ln)
            out[p] = {
                "q": p,
                "valuation": v,
                "leading_unit_mod_q": lead_mod_p2 % p,
                "leading_unit_mod_q2": lead_mod_p2,
                "abs_prec": err,
                "E2_mod_q_frobenius": e2_mod_p,
            }
    return out


def prepare_u_points(curve_info: dict):
    model = curve_info["model"]
    P = (Fraction(curve_info["basis"][0][0]), Fraction(curve_info["basis"][0][1]))
    Q = (Fraction(curve_info["basis"][1][0]), Fraction(curve_info["basis"][1][1]))
    PQ = ell_add_Q(model, P, Q)
    k = curve_info["tamagawa_lcm"]
    if k == 1:
        return (P, Q, PQ)
    return (ell_mul_Q(model, k, P), ell_mul_Q(model, k, Q), ell_mul_Q(model, k, PQ))


def run_cartier_parallel(lib: ctypes.CDLL, qs: list[int], b2: int, b4: int, b6: int, workers: int):
    n = len(qs)
    if n == 0:
        return []
    chunk_size = max(1, (n + workers * 4 - 1) // (workers * 4))
    chunks = [qs[i : i + chunk_size] for i in range(0, n, chunk_size)]

    def run_chunk(chunk: list[int]):
        m = len(chunk)
        arr_p = (ctypes.c_int * m)(*chunk)
        arr_A = (ctypes.c_int * m)()
        arr_B = (ctypes.c_int * m)()
        lib.cartier_batch(m, arr_p, b2, b4, b6, arr_A, arr_B)
        return list(zip(arr_A, arr_B))

    results = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for res in pool.map(run_chunk, chunks):
            results.extend(res)
    return results


def sweep_curve(
    name: str,
    limit: int,
    workers: int,
    lib: ctypes.CDLL,
    compiler: str,
    gp_exe: str,
    outdir: Path | None = None,
    verify_weierstrass: bool = False,
):
    t0 = time.perf_counter()
    info = CURVES[name]
    model = info["model"]
    b_inv = model_invariants(model)
    b2, b4, b6, b8 = b_inv
    u_pts = prepare_u_points(info)
    k_scale = info["tamagawa_lcm"]
    bad_primes = set(info["bad_primes"])

    qs = sieve_primes(limit, start=5)
    t_cart0 = time.perf_counter()
    ab_pairs = run_cartier_parallel(lib, qs, b2, b4, b6, workers)
    t_cart = time.perf_counter() - t_cart0

    # Parallelize division-polynomial height evaluation across chunks
    chunk_size = max(1, (len(qs) + workers * 4 - 1) // (workers * 4))
    indexed_chunks = [
        list(zip(qs[i : i + chunk_size], ab_pairs[i : i + chunk_size]))
        for i in range(0, len(qs), chunk_size)
    ]

    def eval_chunk(chunk):
        c_rows, c_anom, c_pari = [], [], []
        for p, (A, B) in chunk:
            row, detail, needs_pari = compute_curve_prime(
                model, b_inv, u_pts, k_scale, bad_primes, p, A, B, verify_weierstrass
            )
            c_rows.append(row)
            if detail is not None:
                c_anom.append(detail)
            if needs_pari:
                c_pari.append(p)
        return c_rows, c_anom, c_pari

    t_ht0 = time.perf_counter()
    rows, anomalous, pari_needed = [], [], []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for c_rows, c_anom, c_pari in pool.map(eval_chunk, indexed_chunks):
            rows.extend(c_rows)
            anomalous.extend(c_anom)
            pari_needed.extend(c_pari)
    t_ht = time.perf_counter() - t_ht0

    # Certify every exceptional (v >= 1) or unresolved anomalous prime with PARI
    pari_certs = pari_canonical_check(model, info["basis"], pari_needed, gp_exe)
    row_by_q = {r["q"]: r for r in rows}
    for p, cert in pari_certs.items():
        r = row_by_q[p]
        if cert["E2_mod_q_frobenius"] != r["E2_mod_q"]:
            raise ValueError(f"{name} p={p}: Cartier E2={r['E2_mod_q']} != PARI {cert['E2_mod_q_frobenius']}")
        v = cert["valuation"]
        if r["reduction"] == "ordinary":
            # Reconcile our R_scaled mod p^2 against PARI's exact canonical regulator
            expected_mod_p2 = (pow(p, v) * cert["leading_unit_mod_q2"]) % (p * p) if v < 2 else 0
            if expected_mod_p2 != r["R_scaled"]:
                raise ValueError(
                    f"{name} p={p}: R_scaled={r['R_scaled']} != PARI {expected_mod_p2}"
                )
        r["valuation"] = v

    elapsed = time.perf_counter() - t0

    reductions = dict(Counter(r["reduction"] for r in rows))
    ord_rows = [r for r in rows if r["reduction"] in ("ordinary", "anomalous")]
    val_counts = dict(Counter(str(r["valuation"]) for r in ord_rows))
    anom_summary = [
        {"q": r["q"], "a_q": r["a_q"], "valuation": r["valuation"], "E2_mod_q": r["E2_mod_q"]}
        for r in rows
        if r["reduction"] == "anomalous"
    ]
    exceptional = [
        {
            "q": r["q"],
            "a_q": r["a_q"],
            "reduction": r["reduction"],
            "E2_mod_q": r["E2_mod_q"],
            "valuation": r["valuation"],
            "R_scaled": r["R_scaled"],
            "pari_cert": pari_certs.get(r["q"]),
        }
        for r in ord_rows
        if isinstance(r["valuation"], int) and r["valuation"] >= 1
    ]
    e2_zeros = [r["q"] for r in ord_rows if r["E2_mod_q"] == 0]

    summary = {
        "curve": name,
        "conductor": info["conductor"],
        "model": model,
        "basis": info["basis"],
        "tamagawa_lcm": k_scale,
        "u_points_E0": [[str(pt[0]), str(pt[1])] for pt in u_pts],
        "interval": [5, limit],
        "total_primes_checked": len(qs),
        "good_ordinary_total": len(ord_rows),
        "good_ordinary_nonanomalous": reductions.get("ordinary", 0),
        "good_ordinary_anomalous": reductions.get("anomalous", 0),
        "supersingular_count": reductions.get("supersingular", 0),
        "bad_count": reductions.get("bad", 0),
        "valuation_counts": val_counts,
        "anomalous_primes": anom_summary,
        "exceptional_primes": exceptional,
        "E2_zeros_mod_q": e2_zeros,
        "harmonic_sum_good_ordinary": sum(1.0 / r["q"] for r in ord_rows),
        "timings_sec": {
            "cartier": round(t_cart, 3),
            "heights": round(t_ht, 3),
            "total": round(elapsed, 3),
        },
        "compiler": compiler,
        "python": sys.version.split()[0],
    }

    if outdir is not None:
        outdir.mkdir(parents=True, exist_ok=True)
        csv_path = outdir / f"{name}_regulators.csv"
        with csv_path.open("w", encoding="ascii", newline="") as f:
            writer = csv.DictWriter(f, FIELDS, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        summary["csv_sha256_lf"] = hashlib.sha256(csv_path.read_bytes()).hexdigest()
        (outdir / f"{name}_anomalous.json").write_text(
            json.dumps(anomalous, indent=2) + "\n", encoding="ascii"
        )
        (outdir / f"{name}_summary.json").write_text(
            json.dumps(summary, indent=2) + "\n", encoding="ascii"
        )

    return rows, anomalous, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--curves",
        nargs="+",
        default=["433a1", "446d1", "563a1", "571b1", "643a1"],
        choices=list(CURVES.keys()),
    )
    parser.add_argument("--limit", type=int, default=100_000)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--outdir", type=Path, default=HERE / "results")
    parser.add_argument("--verify-weierstrass", action="store_true")
    args = parser.parse_args()

    gp_exe = find_gp()
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        lib, compiler = compile_cartier(Path(tmp))
        all_summaries = {}
        for name in args.curves:
            print(f"=== Running {name} (5 <= q <= {args.limit}) ===", flush=True)
            _, _, summary = sweep_curve(
                name,
                args.limit,
                args.workers,
                lib,
                compiler,
                gp_exe,
                outdir=args.outdir,
                verify_weierstrass=args.verify_weierstrass,
            )
            all_summaries[name] = summary
            exc = [(e["q"], e["valuation"]) for e in summary["exceptional_primes"]]
            anom = [(a["q"], a["valuation"]) for a in summary["anomalous_primes"]]
            print(
                f"  good_ord={summary['good_ordinary_total']} "
                f"(nonanom={summary['good_ordinary_nonanomalous']}, anom={summary['good_ordinary_anomalous']}) | "
                f"ss={summary['supersingular_count']} | bad={summary['bad_count']} | "
                f"exceptional={exc} | anom_vals={anom} | "
                f"time={summary['timings_sec']['total']}s",
                flush=True,
            )
        combined_path = args.outdir / "census_summary.json"
        combined_path.write_text(json.dumps(all_summaries, indent=2) + "\n", encoding="ascii")
        print(f"Wrote combined summary to {combined_path}")


if __name__ == "__main__":
    main()
