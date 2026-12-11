#!/usr/bin/env python3
"""
Generalized Section 3.4 & 3.5 Hecke-row depth-2 p-adic L-function engine
for arbitrary squarefree level N (P^1(Z/NZ), psi(N) cosets).

Supports:
  - build-rows: constructs and validates the BSDROWS2 binary Hecke-row cache.
  - audit: runs small-prime audit comparing (1) Section 3.4 paired depth-2,
    (2) Section 3.5 raw-moment depth-2, (3) direct depth-3 brute-force sum,
    and (4) PARI mspadicseries mod p^2.
  - certify: runs full c_2 mod p^2 computation (both paired & raw-moment) plus
    full Proposition 2.1 / Lemma 2.2 surjectivity and PARI regulator BSD check.
"""

from __future__ import annotations

import argparse
from array import array
import concurrent.futures
from contextlib import contextmanager
import ctypes
import hashlib
import json
import math
import mmap
import os
from pathlib import Path
import platform
import shutil
import struct
import subprocess
import sys
import tempfile
import time

from manin_export import CURVE_CATALOG, export_manin_table, find_gp

HERE = Path(__file__).resolve().parent
C_SRC = HERE / "hecke_general.c"

DEFAULT_CLANG = str(
    Path.home()
    / "Documents/Codex/2026-11-27/g/work/leanenv/lean-4.36.0-windows/bin/clang.exe"
)

I32 = ctypes.c_int32
I64 = ctypes.c_int64
U32 = ctypes.c_uint32
U64 = ctypes.c_uint64


def find_clang() -> str:
    return (
        os.environ.get("BSD_CC")
        or shutil.which("clang")
        or shutil.which("cc")
        or DEFAULT_CLANG
    )


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def little_endian_bytes(code: str, values) -> bytes:
    arr = array(code, values)
    if sys.byteorder != "little":
        arr.byteswap()
    return arr.tobytes()


def compile_engine(work_dir: Path) -> tuple[ctypes.CDLL, list[str], str]:
    clang = find_clang()
    lib_path = work_dir / ("hecke_general.dll" if os.name == "nt" else "hecke_general.so")
    flags = ["-O3", "-shared"]
    if os.name == "nt":
        flags += [
            "--target=x86_64-w64-windows-gnu",
            "-ffreestanding",
            "-nostdlib",
            "-fuse-ld=lld",
            "-Wl,--entry,hecke_dll_main",
        ]
    else:
        flags += ["-fPIC"]
    cmd = [clang, *flags, str(C_SRC), "-o", str(lib_path)]
    subprocess.run(cmd, check=True)
    version = subprocess.check_output([clang, "--version"], text=True).splitlines()[0]
    lib = ctypes.CDLL(str(lib_path))

    pI32 = ctypes.POINTER(I32)
    pI64 = ctypes.POINTER(I64)
    pU32 = ctypes.POINTER(U32)
    pU64 = ctypes.POINTER(U64)

    lib.build_hecke_row_raw.argtypes = [
        I32, I32, I32, I32, I32, I32,
        pI32, pI32, pI32, pI32,
        pI32, pI32, pU64, pI64,
    ]
    lib.build_hecke_row_raw.restype = None

    lib.finalize_hecke_row.argtypes = [
        I32, I32, pU64, pU64, pI32, I32, I32, pU32,
    ]
    lib.finalize_hecke_row.restype = I32

    lib.eval_branch.argtypes = [
        I64, I32, I32, pI32,
        pI32, pI32, pI32, pI32, pI32, pU32,
        pI32,
    ]
    lib.eval_branch.restype = None

    lib.block_paired.argtypes = [
        I64, I64, I32, I32, pI32,
        pI32, pI32, pI32, pI32, pI32, pU32,
        pI32, pI32, pI32, I64,
        pI64,
    ]
    lib.block_paired.restype = None

    lib.block_raw_moments.argtypes = [
        I32, I32, I32, I32, pI32, pI64, pI64,
        pI32, pI32, pI32, pI32, pI32, pU32,
        pI32, I64,
        pI64,
    ]
    lib.block_raw_moments.restype = None

    lib.direct_depth3.argtypes = [
        I32, I32, pI32, pI32, pI32, pI32,
        pI64, I64,
        pI64,
    ]
    lib.direct_depth3.restype = None

    lib.block_paired_r3.argtypes = [
        I64, I64, I32, I32, pI32,
        pI32, pI32, pI32, pI32, pI32, pU32,
        pI32, pI32, pI32, I64,
        pI64,
    ]
    lib.block_paired_r3.restype = None

    lib.block_raw_moments_r3.argtypes = [
        I32, I32, I32, I32, pI32, pI64, pI64,
        pI32, pI32, pI32, pI32, pI32, pU32,
        pI32, I64,
        pI64,
    ]
    lib.block_raw_moments_r3.restype = None

    lib.direct_depth3_r3.argtypes = [
        I32, I32, pI32, pI32, pI32, pI32,
        pI64, I64,
        pI64,
    ]
    lib.direct_depth3_r3.restype = None

    return lib, cmd, version


def compute_ap(model: list[int], p: int) -> int:
    a1, a2, a3, a4, a6 = model
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    inv2 = (p + 1) // 2
    inv4 = (inv2 * inv2) % p
    c2 = (b2 * inv4) % p
    c1 = (b4 * inv2) % p
    c0 = (b6 * inv4) % p
    squares = {x * x % p for x in range(1, p)}
    ap = 0
    for x in range(p):
        val = (((x + c2) * x + c1) * x + c0) % p
        if val != 0:
            ap += -1 if val in squares else 1
    return ap


def eval_cusp_py(a: int, b: int, N: int, base_off, inv_u, mod_tab, symbols) -> int:
    if b == 0:
        return 0
    if b < 0:
        a, b = -a, -b
    prev, older, sign, val = 0, 1, 1, 0
    while b:
        q, r = divmod(a, b)
        cur = q * prev + older
        cm = (sign * prev) % N
        dm = cur % N
        y = base_off[cm] + (dm * inv_u[cm]) % mod_tab[cm]
        val += symbols[y]
        prev, older, sign, a, b = cur, prev, -sign, b, r
    return val


def prepare_c_tables(table: dict, p: int):
    N = table["level"]
    psi_N = table["psi_N"]
    base_off = (I32 * N)(*table["base_off"])
    inv_u = (I32 * N)(*table["inv_u"])
    mod_tab = (I32 * N)(*table["mod_tab"])
    symbols = (I32 * psi_N)(*table["numerators"])
    v_invs_flat = []
    for inv_m in table["invs"]:
        for x in inv_m:
            v_invs_flat.append(x % p)
    v_invs_mod_p = (I32 * (4 * psi_N))(*v_invs_flat)
    return base_off, inv_u, mod_tab, symbols, v_invs_mod_p


def build_rows_cache(
    table: dict,
    p: int,
    out_bin: Path,
    lib: ctypes.CDLL,
    workers: int,
    gp_exe: str | None = None,
) -> dict:
    t0 = time.perf_counter()
    N = table["level"]
    psi_N = table["psi_N"]
    den = table["common_denominator"]
    model = table["model"]
    if N % p == 0:
        raise ValueError(f"p={p} divides level N={N}")
    ap = compute_ap(model, p)
    if ap % p == 0:
        raise ValueError(f"p={p} is supersingular (a_p={ap})")

    base_off, inv_u, mod_tab, symbols, _ = prepare_c_tables(table, p)
    invp = [0] + [pow(x, -1, p) for x in range(1, p)]
    invp_c = (I32 * p)(*invp)
    kernel = [invp[-j % p] for j in range(p)]
    if p * (p - 1) ** 2 >= (1 << 64):
        raise ValueError("Packed convolution digit may overflow uint64")
    packed_kernel = int.from_bytes(little_endian_bytes("Q", kernel), "little")

    reps = table["reps"]
    nums = table["numerators"]

    # Pick representative rows spanning ALL divisor blocks of N for GP spot-checks!
    sample_rows = sorted({0, 1, 5, N - 1, psi_N - 3, psi_N - 2, psi_N - 1} | {min(psi_N - 1, N + k) for k in (0, 1, 17)})
    sample_u_set = sorted({0, 1, p // 3, p - 1})

    def compute_one_row(y: int):
        va, vb, vc, vd = reps[y]
        raw_buf = (I32 * p)()
        inf_val = I32(0)
        b_mod_u64 = (U64 * p)()
        row_sum = I64(0)
        lib.build_hecke_row_raw(
            p, N, va, vb, vc, vd,
            base_off, inv_u, mod_tab, symbols,
            raw_buf, ctypes.byref(inf_val), b_mod_u64, ctypes.byref(row_sum),
        )
        inf_int = inf_val.value

        # EXACT INTEGER HECKE IDENTITY ON EVERY ROW!
        if row_sum.value != ap * nums[y]:
            raise AssertionError(
                f"Hecke row identity failed at y={y} (rep={reps[y]}): "
                f"sum={row_sum.value} != a_p*s={ap * nums[y]}"
            )

        packed = int.from_bytes(bytes(b_mod_u64), "little")
        exp_bytes = (packed * packed_kernel).to_bytes(16 * p, "little")
        exp_c = (U64 * (2 * p)).from_buffer_copy(exp_bytes)
        out_row_u32 = (U32 * (3 + 2 * p))()
        ok = lib.finalize_hecke_row(
            p, inf_int, b_mod_u64, exp_c, invp_c,
            y % p, (47 * y + 13) % p, out_row_u32,
        )
        if not ok:
            raise AssertionError(f"Cauchy convolution mismatch at y={y}")

        row_bytes = bytes(out_row_u32)
        row_samples = {}
        if y in sample_rows:
            for u in sample_u_set:
                row_samples[(y, u)] = raw_buf[u]
            row_samples[(y, p)] = inf_int
        return y, row_bytes, row_samples

    out_bin.parent.mkdir(parents=True, exist_ok=True)
    batch_size = max(16, workers * 4)
    samples = {}
    sha_inc = hashlib.sha256()
    tmp_path = out_bin.with_suffix(".tmp")
    header = struct.pack("<8sIIII", b"BSDROWS2", p, N, psi_N, den)
    sha_inc.update(header)

    # Stream batches directly to disk so peak RAM stays O(workers * p) even for >4 GB caches!
    with tmp_path.open("wb") as f:
        f.write(header)
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            for start in range(0, psi_N, batch_size):
                end_b = min(psi_N, start + batch_size)
                for y, rbytes, rsam in pool.map(compute_one_row, range(start, end_b)):
                    f.write(rbytes)
                    sha_inc.update(rbytes)
                    if rsam:
                        samples.update(rsam)
                if psi_N >= 5000 and p >= 5000 and (end_b == psi_N or end_b % 2000 < batch_size):
                    dt = time.perf_counter() - t0
                    rate = end_b / max(dt, 1e-6)
                    eta = (psi_N - end_b) / max(rate, 1e-6)
                    print(
                        f"      rows {end_b:,}/{psi_N:,} ({100.0 * end_b / psi_N:.1f}%) | "
                        f"{dt:.1f}s elapsed | ETA {eta:.1f}s",
                        flush=True,
                    )
    os.replace(tmp_path, out_bin)

    expected_size = 24 + psi_N * (3 + 2 * p) * 4
    actual_size = out_bin.stat().st_size
    if actual_size != expected_size:
        raise ValueError(f"Unexpected cache size {actual_size} != {expected_size}")
    cache_sha = sha_inc.hexdigest()

    # Optional PARI mseval verification of sampled individual Hecke paths across all divisor blocks
    gp_spots = 0
    if gp_exe is not None:
        pari_max = "12G" if N >= 10000 else ("4G" if N >= 2000 else "1G")
        gp_lines = [
            f'default(parisizemax, "{pari_max}");',
            "{",
            f"E = ellinit({model}); [M, S] = msfromell(E, 1);",
            f"p = {p};",
        ]
        ordered_keys = sorted(samples.keys())
        for y, u in ordered_keys:
            va, vb, vc, vd = reps[y]
            if u == p:
                p1 = "oo" if vc == 0 else f"(p*({va})/({vc}))"
                p2 = "oo" if vd == 0 else f"(p*({vb})/({vd}))"
            else:
                p1 = "oo" if vc == 0 else f"((({va})+({u})*({vc}))/(p*({vc})))"
                p2 = "oo" if vd == 0 else f"((({vb})+({u})*({vd}))/(p*({vd})))"
            gp_lines.append(f"print({den} * mseval(M, S, [{p1}, {p2}]));")
        gp_lines += ["}", "quit(0);"]
        proc = subprocess.run(
            [gp_exe, "-fq", "-s", "512M" if N >= 5000 else "128M"],
            input="\n".join(gp_lines) + "\n",
            text=True,
            capture_output=True,
        )
        if proc.returncode != 0 or any("***" in ln and "Warning:" not in ln for ln in proc.stderr.splitlines()):
            raise RuntimeError(f"GP Hecke path verification failed:\n{proc.stderr[-600:]}")
        gp_vals = [int(x.strip()) for x in proc.stdout.splitlines() if x.strip()]
        expected_vals = [samples[k] for k in ordered_keys]
        if gp_vals != expected_vals:
            raise AssertionError(f"GP individual Hecke path mismatch: {gp_vals[:10]} vs {expected_vals[:10]}")
        gp_spots = len(ordered_keys)

    elapsed = time.perf_counter() - t0
    return {
        "p": p,
        "a_p": ap,
        "level": N,
        "psi_N": psi_N,
        "hecke_entries": psi_N * p,
        "hecke_rows_verified": psi_N,
        "gp_path_spotchecks": gp_spots,
        "cache_file": str(out_bin),
        "cache_bytes": actual_size,
        "cache_sha256": cache_sha,
        "elapsed_sec": round(elapsed, 3),
    }


@contextmanager
def open_rows_mmap(rows_bin: Path, p: int, N: int, psi_N: int, den: int):
    """
    Zero-copy mmap loader for BSDROWS2 caches (handles >4 GB files without
    extra RAM copies or 2 GB ctypes array limits).
    Yields a ctypes.POINTER(U32) pointing directly at byte offset 24.
    """
    expected = 24 + psi_N * (3 + 2 * p) * 4
    actual = rows_bin.stat().st_size
    if actual != expected:
        raise ValueError(f"Row cache length mismatch: {actual} != {expected}")
    with rows_bin.open("rb") as f:
        hdr_bytes = f.read(24)
        hdr = struct.unpack("<8sIIII", hdr_bytes)
        if hdr != (b"BSDROWS2", p, N, psi_N, den):
            raise ValueError(f"Row cache header mismatch: {hdr}")
        mm = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_COPY)
        c0 = ctypes.c_char.from_buffer(mm, 24)
        ptr = ctypes.cast(ctypes.addressof(c0), ctypes.POINTER(U32))
        try:
            yield ptr
        finally:
            del ptr
            del c0
            mm.close()


def gp_basis_str(basis: list) -> str:
    """Format rational or integer basis points for PARI/GP without quoting fractions."""
    pts = [f"[{pt[0]}, {pt[1]}]" for pt in basis]
    return "[" + ", ".join(pts) + "]"


def verify_weighted_packets(
    table: dict, p: int, lib: ctypes.CDLL,
    inv_p, base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows_arr,
    count: int = 13,
):
    """Independently verify W(b) mod p from eval_branch against direct O(p) child sums."""
    N = table["level"]
    Q = p * p
    M3 = Q * p
    bo = table["base_off"]
    iu = table["inv_u"]
    mt = table["mod_tab"]
    syms = table["numerators"]
    for i in range(count):
        a = 1 + (31 * i + 7) % (p - 1)
        k = (i * i * 3217 + 23 * i + 9) % p
        b = k * p + a
        res = (I32 * 2)()
        lib.eval_branch(
            b, p, N, inv_p, base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows_arr, res
        )
        s_direct = eval_cusp_py(b, Q, N, bo, iu, mt, syms)
        w_direct = sum(t * eval_cusp_py(b + t * Q, M3, N, bo, iu, mt, syms) for t in range(p)) % p
        if res[0] != s_direct or res[1] != w_direct:
            raise AssertionError(
                f"Weighted packet check failed at b={b}: C={list(res)} vs direct={[s_direct, w_direct]}"
            )
    return count


def integrate_paired(
    table: dict,
    p: int,
    rows_arr,
    lib: ctypes.CDLL,
    workers: int,
    rank: int = 2,
) -> dict:
    """Section 3.4 paired half-range depth-2 integrator over 1 <= b <= (p^2-1)/2 (rank 2 or 3)."""
    if rank not in (2, 3):
        raise ValueError(f"Unsupported rank={rank}; expected 2 or 3")
    t0 = time.perf_counter()
    N = table["level"]
    den = table["common_denominator"]
    c_inf = table["c_inf"]
    Q = p * p
    ap = compute_ap(table["model"], p)
    alpha = (ap - p * pow(ap, -1, Q)) % Q
    assert (alpha * alpha - ap * alpha + p) % Q == 0
    alpha_inv = pow(alpha, -1, Q)

    base_off, inv_u, mod_tab, symbols, v_invs_mod_p = prepare_c_tables(table, p)
    inv_p = (I32 * p)(0, *[pow(i, -1, p) for i in range(1, p)])

    # Teichmuller digit tables for a in 0..p-1
    p3 = Q * p
    omega = [pow(a, Q, p3) for a in range(p)]
    t1 = (I32 * p)(*[(w // p) % p for w in omega])
    t2 = (I32 * p)(*[w // Q for w in omega])

    # Cross-check discrete-log digit expansion against Fermat quotient formula
    bo, iu, mt, syms = table["base_off"], table["inv_u"], table["mod_tab"], table["numerators"]
    for b in {1, p + 1, Q // 2, Q - 1, *(i * max(1, Q // 131) + 1 for i in range(min(130, Q)))}:
        if b >= Q or b % p == 0:
            continue
        a = b % p
        k = b // p
        j = ((k - t1[a]) * inv_p[a]) % p
        carry = (t1[a] + a * j - k) // p
        h = (-(t2[a] + t1[a] * j + a * j * (j - 1) // 2 + carry) * inv_p[a]) % p
        w = (pow(b, p - 1, p3) - 1) // p
        fermat = (w - p * w * w * pow(2, -1, Q)) * pow((p - 1) * (1 - p * pow(2, -1, Q)), -1, Q) % Q
        if j + p * h != fermat:
            raise AssertionError(f"Discrete-log mismatch at b={b}: {j + p*h} != {fermat}")

    parent = (I32 * p)(*[eval_cusp_py(a, p, N, bo, iu, mt, syms) for a in range(p)])

    packets_ok = verify_weighted_packets(
        table, p, lib, inv_p, base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows_arr, count=13
    )

    end = (Q - 1) // 2 + 1
    pieces = min(max(32, workers * 4), max(1, end - 1))
    kernel_fn = lib.block_paired if rank == 2 else lib.block_paired_r3

    def run_piece(i: int):
        first = 1 + (end - 1) * i // pieces
        last = 1 + (end - 1) * (i + 1) // pieces
        out = (I64 * 3)()
        kernel_fn(
            first, last, p, N, inv_p,
            base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows_arr,
            t1, t2, parent, alpha_inv, out,
        )
        return [first, last, out[0], out[1], out[2]]

    t_int0 = time.perf_counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(run_piece, range(pieces)))
    t_int = time.perf_counter() - t_int0

    coarse = sum(r[2] for r in parts) % Q
    corr = sum(r[3] for r in parts) % p
    half_sum_raw = (coarse + p * corr) % Q
    assert half_sum_raw == sum(r[4] for r in parts) % Q

    # Convert raw half-sum (with clearing denominator `den`) to connected-period and full-period c_r:
    # Full connected-period sum = 2 * half_sum_raw / den (mod p^2)
    # Full Neron-period sum     = Full connected-period / c_inf (mod p^2)
    inv_den = pow(den, -1, Q)
    cr_conn = (2 * half_sum_raw * inv_den) % Q
    cr_full = (cr_conn * pow(c_inf, -1, Q)) % Q

    elapsed = time.perf_counter() - t0
    res = {
        "method": "section_3_4_paired_half_range",
        "rank": rank,
        "p": p,
        "a_p": ap,
        "alpha_mod_p2": alpha,
        "paired_unit_discs": p * (p - 1) // 2,
        "packets_validated": packets_ok,
        "coarse_half_raw": coarse,
        "correction_half_raw_mod_p": corr,
        "half_sum_raw_mod_p2": half_sum_raw,
        f"c{rank}_connected_mod_p2": cr_conn,
        f"c{rank}_full_mod_p2": cr_full,
        "cr_connected_mod_p2": cr_conn,
        "cr_full_mod_p2": cr_full,
        "integration_sec": round(t_int, 4),
        "total_sec": round(elapsed, 4),
    }
    return res


def integrate_raw_moments(
    table: dict,
    p: int,
    rows_arr,
    lib: ctypes.CDLL,
    workers: int,
    rank: int = 2,
) -> dict:
    """Section 3.5 independent full-range raw-moment depth-2 integrator (rank 2 or 3)."""
    if rank not in (2, 3):
        raise ValueError(f"Unsupported rank={rank}; expected 2 or 3")
    t0 = time.perf_counter()
    N = table["level"]
    den = table["common_denominator"]
    c_inf = table["c_inf"]
    Q = p * p
    p3 = Q * p
    ap = compute_ap(table["model"], p)
    alpha = (ap - p * pow(ap, -1, Q)) % Q
    alpha_inv = pow(alpha, -1, Q)

    base_off, inv_u, mod_tab, symbols, v_invs_mod_p = prepare_c_tables(table, p)
    inv_p = (I32 * p)(0, *[pow(i, -1, p) for i in range(1, p)])
    inv_q = (I64 * p)(0, *[pow(i, -1, Q) for i in range(1, p)])

    # Independent BaseLog(a) = log_gamma(a) mod p^2 via (a^(p-1) - 1)/p and LogStep
    half_p = (p + 1) // 2
    inv_pm1_q = pow(p - 1, -1, Q)

    def log_step(h: int) -> int:
        low = h % p
        delta = ((1 - low) * low * half_p) % p
        return (h + p * delta) % Q

    base_log_list = [0]
    for a in range(1, p):
        pw = pow(a, p - 1, p3)
        base_log_list.append((log_step((pw - 1) // p) * inv_pm1_q) % Q)
    base_log = (I64 * p)(*base_log_list)

    bo, iu, mt, syms = table["base_off"], table["inv_u"], table["mod_tab"], table["numerators"]
    parent = (I32 * p)(*[eval_cusp_py(a, p, N, bo, iu, mt, syms) for a in range(p)])

    pieces = min(max(32, workers * 4), p)
    inv_den = pow(den, -1, Q)

    if rank == 2:
        def run_piece_r2(i: int):
            kf = p * i // pieces
            ke = p * (i + 1) // pieces
            out = (I64 * 4)()
            lib.block_raw_moments(
                kf, ke, p, N, inv_p, inv_q, base_log,
                base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows_arr,
                parent, alpha_inv, out,
            )
            return [out[0], out[1], out[2], out[3]]

        t_int0 = time.perf_counter()
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            parts = list(pool.map(run_piece_r2, range(pieces)))
        t_int = time.perf_counter() - t_int0

        b1 = sum(r[0] for r in parts) % Q
        b2 = sum(r[1] for r in parts) % Q
        h1 = sum(r[2] for r in parts) % p
        h2 = sum(r[3] for r in parts) % p

        m1 = (b1 + p * h1) % Q
        m2 = (b2 + p * h2) % Q
        if m1 != 0:
            raise AssertionError(f"Nonzero linear moment M_1={m1} mod {Q} at p={p}")

        half_q = pow(2, -1, Q)
        cr_conn = ((m2 - m1) * half_q * inv_den) % Q
        cr_full = (cr_conn * pow(c_inf, -1, Q)) % Q
        elapsed = time.perf_counter() - t0
        return {
            "method": "section_3_5_raw_moments_full_range",
            "rank": 2,
            "p": p,
            "full_unit_discs": p * (p - 1),
            "base_m1": b1,
            "base_m2": b2,
            "corr_w1_mod_p": h1,
            "corr_w2_mod_p": h2,
            "moment_j_mod_p2": m1,
            "moment_j2_mod_p2": m2,
            "c2_connected_mod_p2": cr_conn,
            "c2_full_mod_p2": cr_full,
            "cr_connected_mod_p2": cr_conn,
            "cr_full_mod_p2": cr_full,
            "integration_sec": round(t_int, 4),
            "total_sec": round(elapsed, 4),
        }

    # Rank 3: M_1, M_2, M_3 mod p^2
    def run_piece_r3(i: int):
        kf = p * i // pieces
        ke = p * (i + 1) // pieces
        out = (I64 * 6)()
        lib.block_raw_moments_r3(
            kf, ke, p, N, inv_p, inv_q, base_log,
            base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows_arr,
            parent, alpha_inv, out,
        )
        return [out[0], out[1], out[2], out[3], out[4], out[5]]

    t_int0 = time.perf_counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(run_piece_r3, range(pieces)))
    t_int = time.perf_counter() - t_int0

    b1 = sum(r[0] for r in parts) % Q
    b2 = sum(r[1] for r in parts) % Q
    b3 = sum(r[2] for r in parts) % Q
    h1 = sum(r[3] for r in parts) % p
    h2 = sum(r[4] for r in parts) % p
    h3 = sum(r[5] for r in parts) % p

    m1 = (b1 + p * h1) % Q
    m2 = (b2 + p * h2) % Q
    m3 = (b3 + p * h3) % Q
    if m1 != 0 or m2 != 0:
        raise AssertionError(f"Nonzero lower moments at rank 3 p={p}: M_1={m1}, M_2={m2} mod {Q}")

    inv6_q = pow(6, -1, Q)
    cr_conn = ((m3 - 3 * m2 + 2 * m1) * inv6_q * inv_den) % Q
    cr_full = (cr_conn * pow(c_inf, -1, Q)) % Q
    elapsed = time.perf_counter() - t0
    return {
        "method": "section_3_5_raw_moments_full_range",
        "rank": 3,
        "p": p,
        "full_unit_discs": p * (p - 1),
        "base_m1": b1,
        "base_m2": b2,
        "base_m3": b3,
        "corr_w1_mod_p": h1,
        "corr_w2_mod_p": h2,
        "corr_w3_mod_p": h3,
        "moment_j_mod_p2": m1,
        "moment_j2_mod_p2": m2,
        "moment_j3_mod_p2": m3,
        "c3_connected_mod_p2": cr_conn,
        "c3_full_mod_p2": cr_full,
        "cr_connected_mod_p2": cr_conn,
        "cr_full_mod_p2": cr_full,
        "integration_sec": round(t_int, 4),
        "total_sec": round(elapsed, 4),
    }


def direct_depth3_check(table: dict, p: int, lib: ctypes.CDLL, rank: int = 2) -> dict:
    """Direct brute-force depth-3 sum over (Z/p^3 Z)^x with zero Hecke cache (small p)."""
    t0 = time.perf_counter()
    N = table["level"]
    den = table["common_denominator"]
    c_inf = table["c_inf"]
    Q = p * p
    M3 = Q * p
    ap = compute_ap(table["model"], p)
    alpha = (ap - p * pow(ap, -1, Q)) % Q
    alpha_inv = pow(alpha, -1, Q)

    exp_list = [0] * M3
    for r in range(1, p):
        u = pow(r, Q, M3)
        for j in range(Q):
            exp_list[u] = j
            u = (u * (p + 1)) % M3
    exp_arr = (I64 * M3)(*exp_list)

    base_off, inv_u, mod_tab, symbols, _ = prepare_c_tables(table, p)
    inv_den = pow(den, -1, Q)

    if rank == 2:
        out = (I64 * 2)()
        lib.direct_depth3(p, N, base_off, inv_u, mod_tab, symbols, exp_arr, alpha_inv, out)
        m1, m2 = out[0], out[1]
        if m1 != 0:
            raise AssertionError(f"Direct depth-3 linear moment nonzero: {m1}")
        half_q = pow(2, -1, Q)
        cr_conn = ((m2 - m1) * half_q * inv_den) % Q
        cr_full = (cr_conn * pow(c_inf, -1, Q)) % Q
        return {
            "method": "direct_depth3_bruteforce",
            "rank": 2,
            "p": p,
            "moment_j_mod_p2": m1,
            "moment_j2_mod_p2": m2,
            "c2_connected_mod_p2": cr_conn,
            "c2_full_mod_p2": cr_full,
            "cr_connected_mod_p2": cr_conn,
            "cr_full_mod_p2": cr_full,
            "elapsed_sec": round(time.perf_counter() - t0, 4),
        }

    out = (I64 * 4)()
    lib.direct_depth3_r3(p, N, base_off, inv_u, mod_tab, symbols, exp_arr, alpha_inv, out)
    m0, m1, m2, m3 = out[0], out[1], out[2], out[3]
    if m0 != 0 or m1 != 0 or m2 != 0:
        raise AssertionError(f"Direct depth-3 lower moments nonzero at rank 3: M0={m0}, M1={m1}, M2={m2}")
    inv6_q = pow(6, -1, Q)
    cr_conn = ((m3 - 3 * m2 + 2 * m1) * inv6_q * inv_den) % Q
    cr_full = (cr_conn * pow(c_inf, -1, Q)) % Q
    return {
        "method": "direct_depth3_bruteforce",
        "rank": 3,
        "p": p,
        "moment_0_mod_p2": m0,
        "moment_j_mod_p2": m1,
        "moment_j2_mod_p2": m2,
        "moment_j3_mod_p2": m3,
        "c3_connected_mod_p2": cr_conn,
        "c3_full_mod_p2": cr_full,
        "cr_connected_mod_p2": cr_conn,
        "cr_full_mod_p2": cr_full,
        "elapsed_sec": round(time.perf_counter() - t0, 4),
    }


def pari_mspadic_and_bsd(table: dict, p: int, gp_exe: str, run_mspadic: bool = True, rank: int = 2) -> dict:
    """
    Independent PARI/GP check (rank 2 or 3):
      - If run_mspadic=True (small p, small/medium N): computes c_r mod p^2 from PARI mspadicseries.
      - Always computes:
          1. Independent ellpadicregulator / log(1+p)^rank for R_gamma (to >= 3 relative digits),
          2. Exact unit root alpha and Euler factor (1 - alpha^-1)^2,
          3. Lemma 2.2 surjectivity witness: multiplicative reduction ord_l(Delta) at bad l | N
             plus smallest good prime l' with a_{l'}^2 - 4*l' nonsquare mod p.
    """
    model = table["model"]
    basis = table["basis"]
    N = table["level"]
    c_inf = table["c_inf"]
    tam = table["tamagawa"]
    msp_block = ""
    if run_mspadic:
        msp_prec = 5
        msp_block = f"""
  my([M, S] = msfromell(E, 1));
  my(Mp = mspadicinit(M, p, {msp_prec}, 0));
  my(mu = mspadicmoments(Mp, S));
  my(L = mspadicseries(mu));
  my(cr = polcoef(L, {rank}));
  if(padicprec(cr, p) < 2, error("insufficient mspadic prec at ", p));
  my(cr_conn = lift(Mod(lift(cr), p^2)));
  my(cr_full = (cr_conn * lift(Mod(1/{c_inf}, p^2))) % p^2);
  print("MSPADIC:", [valuation(cr, p), cr_conn, cr_full]);
"""
    pari_max = "10G" if (run_mspadic and N >= 2000) else "2G"
    gp_code = f"""
default(parisizemax, "{pari_max}");
{{
  my(p = {p}, E = ellinit({model}), B = {gp_basis_str(basis)});
  my(ap = ellap(E, p));
  my(n = 5, R, vR, k);
  while(1,
    R = ellpadicregulator(E, p, n, B) / log(1 + p + O(p^(n+10)))^{rank};
    vR = valuation(R, p);
    k = padicprec(R, p) - vR;
    if(k >= 3, break);
    n += 2;
    if(n > 14, error("regulator precision exhausted"));
  );
  my(R_unit_mod_p2 = lift(Mod(lift(R / p^vR), p^2)));
  my(R_mod_p3 = if(vR >= 0, lift(Mod(lift(R), p^3)), -1));
  my(rts = polrootspadic(x^2 - ap*x + p, p, 8));
  my(al = if(valuation(rts[1], p) == 0, rts[1], rts[2]));
  my(eul = (1 - 1/al)^2);
  my(bsd = {tam} * eul * R);
  my(v_bsd = valuation(bsd, p));
  my(bsd_mod_p2 = lift(Mod(lift(bsd), p^2)));
  my(bsd_unit_mod_p = lift(Mod(lift(bsd / p^v_bsd), p)));
  my(eul_mod_p2 = lift(Mod(lift(eul), p^2)));
  my(al_mod_p2 = lift(Mod(lift(al), p^2)));

  /* Lemma 2.2 surjectivity witnesses: */
  /* (a) Multiplicative reduction ord_l(Delta) at each bad prime l | N */
  my(bad = factor({N})[,1]~);
  my(mult_wit = List());
  for(i = 1, #bad,
    my(l = bad[i], lr = elllocalred(E, l), ord_d = valuation(E.disc, l));
    if(valuation({N}, l) == 1 && ord_d % p != 0,
      listput(mult_wit, [l, ord_d, lr[4]]);
    );
  );
  /* (b) Smallest good prime l' != p with a_{{l'}}^2 - 4*l' nonsquare mod p */
  my(frob_wit = []);
  forprime(l = 2, 500,
    if({N} % l == 0 || l == p, next);
    my(al_l = ellap(E, l), disc_l = al_l^2 - 4*l);
    if(kronecker(disc_l, p) == -1,
      frob_wit = [l, al_l, disc_l];
      break;
    );
  );
  print("REG:", [p, ap, vR, R_unit_mod_p2, R_mod_p3, padicprec(R, p), al_mod_p2, eul_mod_p2, v_bsd, bsd_mod_p2, bsd_unit_mod_p]);
  print("SURJ_MULT:", Vec(mult_wit));
  print("SURJ_FROB:", frob_wit);
{msp_block}
}}
quit(0);
"""
    proc = subprocess.run([gp_exe, "-fq", "-s", "256M" if run_mspadic and N >= 2000 else "128M"], input=gp_code, text=True, capture_output=True)
    if proc.returncode != 0 or any("***" in ln and "Warning:" not in ln for ln in proc.stderr.splitlines()):
        raise RuntimeError(f"PARI check failed at p={p}:\n{proc.stderr[-800:]}")
    parsed = {}
    for ln in proc.stdout.splitlines():
        for key in ("REG:", "SURJ_MULT:", "SURJ_FROB:", "MSPADIC:"):
            if ln.startswith(key):
                parsed[key[:-1]] = json.loads(ln[len(key):].strip())
    reg = parsed["REG"]
    out = {
        "rank": rank,
        "p": reg[0],
        "a_p": reg[1],
        "v_R_gamma": reg[2],
        "R_gamma_unit_mod_p2": reg[3],
        "R_gamma_mod_p3": reg[4],
        "R_gamma_abs_prec": reg[5],
        "alpha_mod_p2": reg[6],
        "euler_sq_mod_p2": reg[7],
        "v_Tam_eul_R": reg[8],
        "Tam_eul_R_mod_p2": reg[9],
        "Tam_eul_R_unit_mod_p": reg[10],
        "lemma22_multiplicative_witnesses": [
            {"ell": w[0], "ord_ell_Delta": w[1], "tamagawa_c_ell": w[2]}
            for w in parsed["SURJ_MULT"]
        ],
        "lemma22_nonsplit_frobenius_witness": {
            "ell": parsed["SURJ_FROB"][0],
            "a_ell": parsed["SURJ_FROB"][1],
            "disc": parsed["SURJ_FROB"][2],
            "legendre_mod_p": -1,
        },
    }
    if "MSPADIC" in parsed:
        ms = parsed["MSPADIC"]
        out["pari_mspadicseries"] = {
            f"v_c{rank}": ms[0],
            f"c{rank}_connected_mod_p2": ms[1],
            f"c{rank}_full_mod_p2": ms[2],
            "cr_full_mod_p2": ms[2],
        }
    return out


def cmd_audit(curve: str, primes: list[int], workers: int, outdir: Path, rank: int | None = None, skip_mspadic: bool = False):
    gp_exe = find_gp()
    table_path = HERE / "tables" / f"manin_table_{curve}.json"
    if not table_path.exists():
        export_manin_table(curve, HERE / "tables", gp_exe)
    table = json.loads(table_path.read_text(encoding="ascii"))
    if rank is None:
        rank = table.get("rank", len(table["basis"]))

    results = {}
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        lib, _, compiler = compile_engine(Path(tmp))
        for p in primes:
            print(f"\n=== AUDIT {curve} (rank {rank}) at p = {p} ===", flush=True)
            cache_path = outdir / f"rows_{curve}_{p}.bin"
            row_info = build_rows_cache(table, p, cache_path, lib, workers=workers, gp_exe=gp_exe)
            with open_rows_mmap(cache_path, p, table["level"], table["psi_N"], table["common_denominator"]) as rows_arr:
                paired = integrate_paired(table, p, rows_arr, lib, workers=workers, rank=rank)
                raw_mom = integrate_raw_moments(table, p, rows_arr, lib, workers=workers, rank=rank)
            d3 = direct_depth3_check(table, p, lib, rank=rank) if p <= 13 else None
            do_msp = (not skip_mspadic) and (table["level"] < 2000 or (table["level"] < 6000 and p <= 7))
            pari = pari_mspadic_and_bsd(table, p, gp_exe, run_mspadic=do_msp, rank=rank)

            # Assert 100% EXACT AGREEMENT mod p^2 across ALL methods!
            cr_p = paired["cr_full_mod_p2"]
            cr_r = raw_mom["cr_full_mod_p2"]
            cr_bsd = pari["Tam_eul_R_mod_p2"]
            assert cr_p == cr_r, f"Paired {cr_p} != RawMom {cr_r}"
            assert cr_p == cr_bsd, f"Paired {cr_p} != Tam*eul*R {cr_bsd}"
            if d3 is not None:
                assert cr_p == d3["cr_full_mod_p2"], f"Paired {cr_p} != DirectDepth3 {d3['cr_full_mod_p2']}"
            cr_gp = None
            if do_msp:
                cr_gp = pari["pari_mspadicseries"]["cr_full_mod_p2"]
                assert cr_p == cr_gp, f"Paired {cr_p} != PARI mspadicseries {cr_gp}"

            print(
                f"  PASS p={p}: a_p={row_info['a_p']}, rows={row_info['hecke_rows_verified']}/{table['psi_N']} OK, "
                f"gp_paths={row_info['gp_path_spotchecks']} OK | "
                f"c{rank}_full mod p^2 = {cr_p} (paired={cr_p}, raw_mom={cr_r}, "
                f"depth3={d3['cr_full_mod_p2'] if d3 else 'skip'}, "
                f"mspadic={cr_gp if cr_gp is not None else 'skip'}, Tam*eul*R={cr_bsd})",
                flush=True,
            )
            results[str(p)] = {
                "rows": row_info,
                "paired": paired,
                "raw_moments": raw_mom,
                "direct_depth3": d3,
                "pari": pari,
                "all_methods_exact_match_mod_p2": True,
            }

    outdir.mkdir(parents=True, exist_ok=True)
    report_path = outdir / f"audit_{curve}_small_primes.json"
    report = {
        "curve": curve,
        "rank": rank,
        "level": table["level"],
        "psi_N": table["psi_N"],
        "c_inf": table["c_inf"],
        "tamagawa": table["tamagawa"],
        "primes": primes,
        "compiler": compiler,
        "python": platform.python_version(),
        "results": results,
        "overall_status": "PASS",
    }
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="ascii")
    print(f"\nALL SMALL-PRIME AUDITS PASSED! Wrote {report_path}")


def cmd_certify(curve: str, p: int, workers: int, outdir: Path, rank: int | None = None):
    t_total0 = time.perf_counter()
    gp_exe = find_gp()
    table_path = HERE / "tables" / f"manin_table_{curve}.json"
    if not table_path.exists():
        export_manin_table(curve, HERE / "tables", gp_exe)
    table = json.loads(table_path.read_text(encoding="ascii"))
    if rank is None:
        rank = table.get("rank", len(table["basis"]))
    N = table["level"]
    psi_N = table["psi_N"]

    outdir.mkdir(parents=True, exist_ok=True)
    cache_path = outdir / f"rows_{curve}_{p}.bin"

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        lib, compile_cmd, compiler = compile_engine(Path(tmp))

        print(f"[1/4] Building {psi_N} x {p} = {psi_N * p:,} Hecke-row table & convolutions (rank {rank})...", flush=True)
        row_info = build_rows_cache(table, p, cache_path, lib, workers=workers, gp_exe=gp_exe)
        print(
            f"      Done in {row_info['elapsed_sec']}s | {row_info['hecke_rows_verified']}/{psi_N} Hecke rows OK | "
            f"{row_info['gp_path_spotchecks']} GP path spot-checks OK | sha256={row_info['cache_sha256'][:16]}...",
            flush=True,
        )

        with open_rows_mmap(cache_path, p, N, psi_N, table["common_denominator"]) as rows_arr:
            print(f"[2/4] Integrating {p*(p-1)//2:,} paired unit discs (Section 3.4, rank {rank})...", flush=True)
            paired = integrate_paired(table, p, rows_arr, lib, workers=workers, rank=rank)
            cr_full = paired["cr_full_mod_p2"]
            v_tag = 1 if (cr_full % p == 0 and cr_full != 0) else (0 if cr_full % p != 0 else ">=2")
            print(
                f"      Done in {paired['integration_sec']}s (total {paired['total_sec']}s) | "
                f"c{rank}_full mod {p}^2 = {cr_full} (v_p = {v_tag})",
                flush=True,
            )

            print(f"[3/4] Independent full-range raw-moment integration over {p*(p-1):,} discs (Section 3.5, rank {rank})...", flush=True)
            raw_mom = integrate_raw_moments(table, p, rows_arr, lib, workers=workers, rank=rank)
            assert raw_mom["cr_full_mod_p2"] == cr_full, (
                f"Section 3.4 ({cr_full}) != Section 3.5 ({raw_mom['cr_full_mod_p2']})"
            )
            assert raw_mom["cr_connected_mod_p2"] == paired["cr_connected_mod_p2"]
            m_check = f"M1 = {raw_mom['moment_j_mod_p2']}" + (f", M2 = {raw_mom['moment_j2_mod_p2']}" if rank == 3 else "")
            print(
                f"      Done in {raw_mom['integration_sec']}s (total {raw_mom['total_sec']}s) | "
                f"{m_check} | c{rank}_full mod {p}^2 = {raw_mom['cr_full_mod_p2']} -> EXACT MATCH!",
                flush=True,
            )

        print(f"[4/4] PARI/GP Proposition 2.1 verification (rank {rank}, Lemma 2.2 surjectivity + ellpadicregulator BSD)...", flush=True)
        pari = pari_mspadic_and_bsd(table, p, gp_exe, run_mspadic=False, rank=rank)

    v_cr = 0 if cr_full % p != 0 else (1 if cr_full != 0 else 2)
    v_R = pari["v_R_gamma"]
    cr_unit = (cr_full // p) % p if v_cr == 1 else (cr_full % p)
    bsd_unit = pari["Tam_eul_R_unit_mod_p"]
    bsd_quotient_mod_p = (cr_unit * pow(bsd_unit, -1, p)) % p

    assert v_cr == 1 and v_R == 1, f"Expected v_c{rank}=v_R=1, got v_c{rank}={v_cr}, v_R={v_R}"
    assert cr_full == pari["Tam_eul_R_mod_p2"], (
        f"Exact mod p^2 BSD mismatch: c{rank}_full={cr_full} != Tam*eul*R={pari['Tam_eul_R_mod_p2']}"
    )
    assert bsd_quotient_mod_p == 1, f"BSD quotient mod p = {bsd_quotient_mod_p} != 1"
    assert len(pari["lemma22_multiplicative_witnesses"]) >= 1
    assert pari["lemma22_nonsplit_frobenius_witness"]["legendre_mod_p"] == -1

    total_elapsed = round(time.perf_counter() - t_total0, 3)

    cert = {
        "curve": curve,
        "rank": rank,
        "p": p,
        "model": table["model"],
        "basis": table["basis"],
        "level": N,
        "psi_N": psi_N,
        "discriminant": table["discriminant"],
        "c_inf": table["c_inf"],
        "tamagawa": table["tamagawa"],
        "common_denominator": table["common_denominator"],
        "manin_table_sha256": sha256_file(table_path),
        "rows_cache": row_info,
        "section_3_4_paired": paired,
        "section_3_5_raw_moments": raw_mom,
        "pari_certificate": pari,
        "proposition_2_1_verdict": {
            "rank": rank,
            "v_p_R_gamma": v_R,
            f"v_p_c{rank}_full": v_cr,
            f"c{rank}_full_mod_p2": cr_full,
            f"c{rank}_full_div_p_mod_p": cr_unit,
            "Tam_eul_R_mod_p2": pari["Tam_eul_R_mod_p2"],
            "Tam_eul_R_div_p_mod_p": bsd_unit,
            "bsd_quotient_mod_p": bsd_quotient_mod_p,
            "exact_mod_p2_match": cr_full == pari["Tam_eul_R_mod_p2"],
            "zero_slack_sha_trivial": (v_cr == v_R == 1 and bsd_quotient_mod_p == 1),
            "surjectivity_lemma_2_2_verified": True,
            "conclusion": f"Sha({curve}/Q)[{p}^inf] = 0",
        },
        "total_elapsed_sec": total_elapsed,
        "compiler": compiler,
        "python": platform.python_version(),
        "c_source_sha256": sha256_file(C_SRC),
    }

    cert_path = outdir / f"certificate_{curve}_p{p}.json"
    cert_path.write_text(json.dumps(cert, indent=2) + "\n", encoding="ascii")
    print(f"\n=== CERTIFICATE COMPLETE (rank {rank}): Sha({curve}/Q)[{p}^inf] = 0 ===")
    print(f"  v_{p}(c_{rank}) = {v_cr}, c_{rank}_full = {cr_unit} * {p} = {cr_full} (mod {p}^2)")
    print(f"  v_{p}(R_gamma) = {v_R}, Tam * (1 - alpha^-1)^2 * R_gamma = {pari['Tam_eul_R_mod_p2']} (mod {p}^2)")
    print(f"  p-adic BSD quotient mod {p} = {bsd_quotient_mod_p} (EXACT!)")
    print(f"  Lemma 2.2 surjectivity: mult={pari['lemma22_multiplicative_witnesses']}, frob={pari['lemma22_nonsplit_frobenius_witness']}")
    print(f"  Total wall time: {total_elapsed}s | Receipt: {cert_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)

    pa = sub.add_parser("audit")
    pa.add_argument("curve", choices=list(CURVE_CATALOG.keys()))
    pa.add_argument("--primes", type=int, nargs="+", default=[7, 11, 13])
    pa.add_argument("--rank", type=int, choices=[2, 3], default=None)
    pa.add_argument("--skip-mspadic", action="store_true")
    pa.add_argument("--workers", type=int, default=8)
    pa.add_argument("--outdir", type=Path, default=HERE / "results" / "audit")

    pc = sub.add_parser("certify")
    pc.add_argument("curve", choices=list(CURVE_CATALOG.keys()))
    pc.add_argument("p", type=int)
    pc.add_argument("--rank", type=int, choices=[2, 3], default=None)
    pc.add_argument("--workers", type=int, default=8)
    pc.add_argument("--outdir", type=Path)

    args = parser.parse_args()
    if args.cmd == "audit":
        cmd_audit(args.curve, args.primes, args.workers, args.outdir, rank=args.rank, skip_mspadic=args.skip_mspadic)
    elif args.cmd == "certify":
        out = args.outdir or (HERE / "results" / f"{args.curve}_p{args.p}")
        cmd_certify(args.curve, args.p, args.workers, out, rank=args.rank)


if __name__ == "__main__":
    main()
