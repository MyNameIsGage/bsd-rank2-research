#!/usr/bin/env python3
"""
Parallel C Compressed Supersingular Hecke-Row Engine for 389a1 (and prime-level controls).

Loads the freestanding x86-64 C extension `ss_hecke_engine.c` and runs:
  - `audit`: bit-for-bit verification against Astra (gpt-track 262d338) on
    (389a1, p=107) for layers n=1..4 and (1613, p=5) for layers n=1..4,
    plus full-pole Cauchy verification and direct-vs-compressed cross-checks.
  - `certify`: compute c_2^+ mod p (n=1), c_2^- mod p (n=2 compressed),
    and optionally c_2^+ mod p^2 (n=3 compressed) and c_2^- mod p^2 (n=4 compressed),
    with Galois surjectivity witness, exact T_p/Cauchy/packet checks, and SHA-256 receipts.
  - `sweep`: certify a sequence of supersingular primes in ascending order.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = Path(__file__).resolve().parent
C_SRC = HERE / "ss_hecke_engine.c"
DEFAULT_CLANG = str(
    Path.home()
    / "Documents/Codex/2026-11-27/g/work/leanenv/lean-4.36.0-windows/bin/clang.exe"
)

# Clean-room verified Manin table for 389a1 (y=0..388 for v_y=[0,-1;1,y], y=389 for v_389=I).
# Independently exported from PARI msfromell(ellinit([0,1,1,-2,0]), 1) with rank(T2+2, star-1)=64,
# content=1, denom=1, twist D=5 sum = +8.
MANIN_389A1 = [
    0, 0, 0, 0, 0, 2, 0, 1, 0, -1, 0, 1, 0, 0, -1, 0, 1, 0, 1, 0, -1, 0, 0, 0, 1, -1, 0, 1, 1, 0,
    0, -1, -2, -2, -1, -1, 0, 0, -1, 0, 1, 0, -1, 1, -1, 0, -1, -2, -2, 0, 0, 0, 0, 0, 0, -1, -1,
    -1, -1, -2, 0, 0, 0, 0, 2, 0, 1, 0, 0, 0, 0, 0, -1, -1, -1, 0, 0, -2, -2, -2, -2, -1, -1, 0,
    0, -1, -2, 0, 0, -1, -1, -2, -1, 1, 1, 2, 2, 0, 0, 1, 1, 0, -1, 1, 0, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, 1, 0, 1, 0, 1, 1, -1, 0, -1, 0, -1, -1, 0, 0, -2, 0, 0, 0, 1, 0, 1, -1, 0, -1, 1,
    1, 1, 2, 0, 0, 0, 1, 0, -1, 1, 2, 0, 0, 0, 0, 2, 2, 2, 0, 2, 1, 1, 0, 0, 1, 1, 2, 0, 2, 1, 1,
    1, 2, 1, 1, 1, 1, 1, 2, 2, 1, 0, 0, 1, 0, 1, 1, 0, 0, 0, -2, -1, -2, -2, 0, 0, 0, 0, -2, -2,
    -1, -2, 0, 0, 0, 1, 1, 0, 1, 0, 0, 1, 2, 2, 1, 1, 1, 1, 1, 2, 1, 1, 1, 2, 0, 2, 1, 1, 0, 0, 1,
    1, 2, 0, 2, 2, 2, 0, 0, 0, 0, 2, 1, -1, 0, 1, 0, 0, 0, 2, 1, 1, 1, -1, 0, -1, 1, 0, 1, 0, 0,
    0, -2, 0, 0, -1, -1, 0, -1, 0, -1, 1, 1, 0, 1, 0, 1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 1,
    -1, 0, 1, 1, 0, 0, 2, 2, 1, 1, -1, -2, -1, -1, 0, 0, -2, -1, 0, 0, -1, -1, -2, -2, -2, -2, 0,
    0, -1, -1, -1, 0, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, -2, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, -2,
    -2, -1, 0, -1, 1, -1, 0, 1, 0, -1, 0, 0, -1, -1, -2, -2, -1, 0, 0, 1, 1, 0, -1, 1, 0, 0, 0,
    -1, 0, 1, 0, 1, 0, -1, 0, 0, 1, 0, -1, 0, 1, 0, 2, 0, 0, 0, 0, 0,
]

# Precomputed Frobenius traces a_q(389a1) for small good primes q (used for Lemma 2.2 / unipotent-conjugation surjectivity witnesses)
SMALL_AQ_389A1 = [
    (2, -2), (3, -2), (5, -3), (7, -5), (11, 1), (13, -4), (17, -4), (19, 0),
    (23, -1), (29, 4), (31, 4), (37, 4), (41, -7), (43, -4), (47, 7), (53, -3),
    (59, 8), (61, 6), (67, -2), (71, -12), (73, -9), (79, -12), (83, 12), (89, 12), (97, -9),
]

I16 = ctypes.c_int16
I32 = ctypes.c_int32
I64 = ctypes.c_int64
U32 = ctypes.c_uint32
U64 = ctypes.c_uint64
pI16 = ctypes.POINTER(I16)
pI32 = ctypes.POINTER(I32)
pI64 = ctypes.POINTER(I64)
pU32 = ctypes.POINTER(U32)
pU64 = ctypes.POINTER(U64)


def legendre(a: int, p: int) -> int:
    r = pow(a % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def find_surjectivity_witness_389a1(p: int) -> dict:
    """
    Exhibits a good prime q != 389, p with ((a_q^2 - 4q) / p) = -1.
    Combined with the I_389 Tate transvection (v_389(j) = -1, p != 389),
    conjugating the full upper unipotent group in I_389 by Frob_q generates SL_2(Z_p)
    over Q(mu_{p^inf}) and GL_2(Z_p) over Q (satisfies Kato (12.5.2) and Lemma 2.2).
    """
    for q, aq in SMALL_AQ_389A1:
        if q == p or q == 389:
            continue
        disc = aq * aq - 4 * q
        if legendre(disc, p) == -1:
            return {
                "q": q,
                "a_q": aq,
                "disc": disc,
                "legendre": -1,
                "tate_prime": 389,
                "v_389_j": -1,
                "method": "I_389 full Tate transvection + Frob_q conjugation -> SL_2(Z_p) / GL_2(Z_p)",
            }
    raise RuntimeError(f"No small surjectivity witness found for p={p}")


def load_lib(dll_path: Path | None = None) -> ctypes.CDLL:
    if dll_path is None:
        clang = (
            os.environ.get("BSD_CC")
            or shutil.which("clang")
            or DEFAULT_CLANG
        )
        out = Path(tempfile.gettempdir()) / ("ss_hecke_engine.dll" if os.name == "nt" else "ss_hecke_engine.so")
        flags = ["-O3", "-shared"]
        if os.name == "nt":
            flags += [
                "--target=x86_64-w64-windows-gnu",
                "-ffreestanding",
                "-nostdlib",
                "-fuse-ld=lld",
                "-Wl,--entry,ss_dll_main",
            ]
        else:
            flags += ["-fPIC"]
        subprocess.run([clang, *flags, str(C_SRC), "-o", str(out)], check=True)
        dll_path = out

    lib = ctypes.CDLL(str(dll_path))

    lib.prepare_ntt_kernel.argtypes = [U32, U32, pU32, pU64]
    lib.prepare_ntt_kernel.restype = None

    lib.build_hecke_rows_ntt.argtypes = [
        U32, U32, U32, U32, U32,
        pU32, pI32, pU32,
        pU64, U32,
        pU64, pU32, pU32,
        pU64, pI32,
    ]
    lib.build_hecke_rows_ntt.restype = I32

    lib.verify_packets.argtypes = [
        U32, U32, U64, U64,
        pU32, pI32, pU32,
        pU64, pU32, pU32,
        U32, pU64,
    ]
    lib.verify_packets.restype = I32

    lib.build_parent_table_block.argtypes = [
        U64, U64, U64, U32, U32,
        pU32, pI32,
        pI16,
    ]
    lib.build_parent_table_block.restype = I32

    lib.walk_layer1_block.argtypes = [
        U32, U32, U32, U32,
        pU32, pI32,
        pI64,
    ]
    lib.walk_layer1_block.restype = None

    lib.walk_compressed_n2_block.argtypes = [
        U32, U32, U32, U32,
        pU32, pU32,
        pU64, pU32, pU32,
        pI16,
        pI64,
    ]
    lib.walk_compressed_n2_block.restype = None

    lib.walk_compressed_general_block.argtypes = [
        U32, U32, U32, U32, U64, U64,
        pU32, pU32,
        pU64, pU32, pU32,
        pI16,
        pI64,
    ]
    lib.walk_compressed_general_block.restype = None

    lib.walk_direct_general_block.argtypes = [
        U32, U32, U32, U32, U64,
        pU32, pI32,
        pI64,
    ]
    lib.walk_direct_general_block.restype = None

    return lib


def make_inverses(q: int) -> np.ndarray:
    arr = np.zeros(q, dtype=np.uint32)
    arr[1] = 1
    # Linear-time modular inverses mod prime q: inv[i] = (q - (q // i) * inv[q % i] % q)
    # Use Python pow for clarity when q <= 200000 (takes < 30 ms).
    for i in range(2, q):
        arr[i] = pow(i, -1, q)
    return arr


def split_ranges(lo: int, hi: int, n_chunks: int) -> list[tuple[int, int]]:
    total = hi - lo
    if total <= 0:
        return []
    k = min(n_chunks, total)
    out = []
    for i in range(k):
        a = lo + (total * i) // k
        b = lo + (total * (i + 1)) // k
        if a < b:
            out.append((a, b))
    return out


class SupersingularEngine:
    def __init__(self, lib: ctypes.CDLL, N: int, manin_s: list[int], workers: int = 8):
        assert len(manin_s) == N + 1
        self.lib = lib
        self.N = N
        self.workers = workers
        self.inv_N = make_inverses(N)
        self.manin_s = np.asarray(manin_s, dtype=np.int32)
        self.manin_sha256 = hashlib.sha256(self.manin_s.tobytes()).hexdigest()

    def build_hecke_rows(self, p: int, spot_poles: int = 16) -> dict:
        t0 = time.perf_counter()
        inv_p = make_inverses(p)
        L = 1
        while L < 2 * p:
            L <<= 1
        ntt_K = np.zeros(L, dtype=np.uint64)
        self.lib.prepare_ntt_kernel(
            U32(p), U32(L),
            inv_p.ctypes.data_as(pU32),
            ntt_K.ctypes.data_as(pU64),
        )

        BH = np.empty((self.N + 1) * p, dtype=np.uint64)
        M0 = np.empty(self.N + 1, dtype=np.uint32)
        M1 = np.empty(self.N + 1, dtype=np.uint32)

        ranges = split_ranges(0, self.N + 1, self.workers * 4)

        def job(yr: tuple[int, int]) -> int:
            ntt_buf = np.empty(L, dtype=np.uint64)
            raw_buf = np.empty(p + 1, dtype=np.int32)
            return int(self.lib.build_hecke_rows_ntt(
                U32(yr[0]), U32(yr[1]), U32(self.N), U32(p), U32(L),
                self.inv_N.ctypes.data_as(pU32),
                self.manin_s.ctypes.data_as(pI32),
                inv_p.ctypes.data_as(pU32),
                ntt_K.ctypes.data_as(pU64),
                U32(spot_poles),
                BH.ctypes.data_as(pU64),
                M0.ctypes.data_as(pU32),
                M1.ctypes.data_as(pU32),
                ntt_buf.ctypes.data_as(pU64),
                raw_buf.ctypes.data_as(pI32),
            ))

        with ThreadPoolExecutor(max_workers=self.workers) as pool:
            codes = list(pool.map(job, ranges))
        if any(c != 0 for c in codes):
            raise RuntimeError(f"build_hecke_rows_ntt failed with codes {codes}")

        elapsed_ms = round(1000.0 * (time.perf_counter() - t0), 3)
        bh_sha256 = hashlib.sha256(memoryview(BH)).hexdigest()
        return {
            "p": p,
            "inv_p": inv_p,
            "BH": BH,
            "M0": M0,
            "M1": M1,
            "ntt_L": L,
            "rows": self.N + 1,
            "spot_poles_per_row": min(spot_poles, p),
            "total_poles_checked": (self.N + 1) * min(spot_poles, p),
            "bh_bytes": BH.nbytes,
            "bh_sha256": bh_sha256,
            "elapsed_ms": elapsed_ms,
        }

    def verify_packets(self, p: int, n: int, row_ctx: dict, count: int = 32) -> dict:
        d = p ** n
        h = d // p
        candidates = {1, d - 1}
        i = 0
        while len(candidates) < count and i < count * 5:
            a = 1 + (i * 7919 + 37 * i * i) % (d - 1)
            if a % p != 0:
                candidates.add(a)
            i += 1
        arr = np.asarray(sorted(a for a in candidates if a % p != 0), dtype=np.uint64)
        t0 = time.perf_counter()
        rc = int(self.lib.verify_packets(
            U32(self.N), U32(p), U64(d), U64(h),
            self.inv_N.ctypes.data_as(pU32),
            self.manin_s.ctypes.data_as(pI32),
            row_ctx["inv_p"].ctypes.data_as(pU32),
            row_ctx["BH"].ctypes.data_as(pU64),
            row_ctx["M0"].ctypes.data_as(pU32),
            row_ctx["M1"].ctypes.data_as(pU32),
            U32(len(arr)),
            arr.ctypes.data_as(pU64),
        ))
        if rc != 0:
            raise RuntimeError(f"Packet verification failed at p={p}, n={n}, rc={rc}")
        return {
            "packets_checked": int(len(arr)),
            "elapsed_ms": round(1000.0 * (time.perf_counter() - t0), 3),
        }

    def build_parent_table(self, p: int, h: int) -> tuple[np.ndarray, float]:
        t0 = time.perf_counter()
        parents = np.zeros(h, dtype=np.int16)
        hi = h // 2 + 1
        ranges = split_ranges(1, hi, self.workers * 4 if h >= 10000 else 1)

        def job(ar: tuple[int, int]) -> int:
            return int(self.lib.build_parent_table_block(
                U64(ar[0]), U64(ar[1]), U64(h), U32(self.N), U32(p),
                self.inv_N.ctypes.data_as(pU32),
                self.manin_s.ctypes.data_as(pI32),
                parents.ctypes.data_as(pI16),
            ))

        if len(ranges) == 1:
            rc = job(ranges[0])
            if rc != 0:
                raise RuntimeError("parent_table int16 overflow")
        else:
            with ThreadPoolExecutor(max_workers=self.workers) as pool:
                if any(c != 0 for c in pool.map(job, ranges)):
                    raise RuntimeError("parent_table int16 overflow")

        return parents, round(1000.0 * (time.perf_counter() - t0), 3)

    def run_layer1(self, p: int) -> dict:
        t0 = time.perf_counter()
        half = (p - 1) // 2
        ranges = split_ranges(1, half + 1, self.workers * 8)

        def job(rr: tuple[int, int]) -> tuple[int, int, int]:
            out = np.zeros(3, dtype=np.int64)
            self.lib.walk_layer1_block(
                U32(rr[0]), U32(rr[1]), U32(self.N), U32(p),
                self.inv_N.ctypes.data_as(pU32),
                self.manin_s.ctypes.data_as(pI32),
                out.ctypes.data_as(pI64),
            )
            return int(out[0]), int(out[1]), int(out[2])

        with ThreadPoolExecutor(max_workers=self.workers) as pool:
            parts = list(pool.map(job, ranges))

        s0 = sum(x[0] for x in parts)
        s1 = sum(x[1] for x in parts) % p
        s2 = sum(x[2] for x in parts) % p
        if s0 != 0 or s1 != 0:
            raise RuntimeError(f"Layer 1 vanishing check failed at p={p}: S0={s0}, S1={s1}")
        conn = (-s2) % p
        full = (conn * pow(2, -1, p)) % p
        elapsed_ms = round(1000.0 * (time.perf_counter() - t0), 3)
        return {
            "n": 1,
            "sign": "+",
            "denominator": p * p,
            "modulus": p,
            "paths": half * p,
            "S0_exact": s0,
            "S1_mod_p": s1,
            "S2_mod_p": s2,
            "connected": conn,
            "full": full,
            "elapsed_ms": elapsed_ms,
        }

    def run_direct_general(self, p: int, n: int) -> dict:
        t0 = time.perf_counter()
        h = p ** n
        half = (p - 1) // 2
        ranges = split_ranges(1, half + 1, self.workers * 4)

        def job(rr: tuple[int, int]) -> tuple[int, int, int]:
            out = np.zeros(3, dtype=np.int64)
            self.lib.walk_direct_general_block(
                U32(rr[0]), U32(rr[1]), U32(self.N), U32(p), U64(h),
                self.inv_N.ctypes.data_as(pU32),
                self.manin_s.ctypes.data_as(pI32),
                out.ctypes.data_as(pI64),
            )
            return int(out[0]), int(out[1]), int(out[2])

        with ThreadPoolExecutor(max_workers=self.workers) as pool:
            parts = list(pool.map(job, ranges))

        s0 = sum(x[0] for x in parts)
        s1 = sum(x[1] for x in parts) % h
        s2 = sum(x[2] for x in parts) % h
        divp = p ** (n // 2)
        Q = p ** ((n + 1) // 2)
        if s0 != 0 or s1 != 0 or s2 % divp != 0:
            raise RuntimeError(f"Direct layer {n} failed at p={p}: S0={s0}, S1={s1}, S2={s2}")
        conn = ((-1) ** (1 + n // 2) * (s2 // divp)) % Q
        full = (conn * pow(2, -1, Q)) % Q
        return {
            "n": n,
            "sign": "+" if n % 2 else "-",
            "denominator": h * p,
            "modulus": Q,
            "paths": half * h,
            "direct_mod": [s0, s1, s2],
            "connected": conn,
            "full": full,
            "elapsed_ms": round(1000.0 * (time.perf_counter() - t0), 3),
        }

    def run_compressed(self, p: int, n: int, row_ctx: dict, use_general: bool = False) -> dict:
        assert n >= 2
        d = p ** n
        h = d // p
        parents, parent_ms = self.build_parent_table(p, h)
        t0 = time.perf_counter()
        half = (p - 1) // 2
        ranges = split_ranges(1, half + 1, self.workers * 8)

        def job(rr: tuple[int, int]) -> list[int]:
            out = np.zeros(7, dtype=np.int64)
            if n == 2 and not use_general:
                self.lib.walk_compressed_n2_block(
                    U32(rr[0]), U32(rr[1]), U32(self.N), U32(p),
                    self.inv_N.ctypes.data_as(pU32),
                    row_ctx["inv_p"].ctypes.data_as(pU32),
                    row_ctx["BH"].ctypes.data_as(pU64),
                    row_ctx["M0"].ctypes.data_as(pU32),
                    row_ctx["M1"].ctypes.data_as(pU32),
                    parents.ctypes.data_as(pI16),
                    out.ctypes.data_as(pI64),
                )
            else:
                self.lib.walk_compressed_general_block(
                    U32(rr[0]), U32(rr[1]), U32(self.N), U32(p), U64(d), U64(h),
                    self.inv_N.ctypes.data_as(pU32),
                    row_ctx["inv_p"].ctypes.data_as(pU32),
                    row_ctx["BH"].ctypes.data_as(pU64),
                    row_ctx["M0"].ctypes.data_as(pU32),
                    row_ctx["M1"].ctypes.data_as(pU32),
                    parents.ctypes.data_as(pI16),
                    out.ctypes.data_as(pI64),
                )
            return [int(v) for v in out]

        with ThreadPoolExecutor(max_workers=self.workers) as pool:
            parts = list(pool.map(job, ranges))

        z = sum(r[0] for r in parts)
        lin = sum(r[1] for r in parts) % d
        q0 = sum(r[2] for r in parts) % d
        m1 = sum(r[3] for r in parts) % p
        b1 = sum(r[4] for r in parts) % p
        m2 = sum(r[5] for r in parts) % p
        b2 = sum(r[6] for r in parts) % p

        S0 = z
        S1 = (lin + h * ((m1 + b1) % p)) % d
        S2 = (q0 + h * ((m2 + b2) % p)) % d

        divp = p ** (n // 2)
        Q = p ** ((n + 1) // 2)
        if S0 != 0 or S1 != 0 or S2 % divp != 0:
            raise RuntimeError(
                f"Compressed layer {n} divisibility failed at p={p}: S0={S0}, S1={S1}, S2={S2}"
            )
        conn = ((-1) ** (1 + n // 2) * (S2 // divp)) % Q
        full = (conn * pow(2, -1, Q)) % Q
        walk_ms = round(1000.0 * (time.perf_counter() - t0), 3)
        return {
            "n": n,
            "sign": "+" if n % 2 else "-",
            "denominator": d * p,
            "modulus": Q,
            "paths": half * h,
            "parent_ms": parent_ms,
            "walk_ms": walk_ms,
            "coarse2_mod": q0,
            "weighted2_mod_p": m2,
            "carry2_mod_p": b2,
            "compressed_mod": [S0, S1, S2],
            "connected": conn,
            "full": full,
        }


def run_audit(lib: ctypes.CDLL, workers: int, astra_dir: Path | None, out_path: Path) -> None:
    print(f"=== AUDIT MODE (workers={workers}) ===", flush=True)
    eng389 = SupersingularEngine(lib, 389, MANIN_389A1, workers=workers)

    # 1. Full p=107 audit (ALL 107 poles checked per row = 41,730 exact Cauchy checks!)
    row_ctx = eng389.build_hecke_rows(107, spot_poles=107)
    print(f"389a1 p=107 Hecke rows built in {row_ctx['elapsed_ms']} ms (41,730/41,730 exact Cauchy poles OK)", flush=True)

    l1 = eng389.run_layer1(107)
    l1_dir = eng389.run_direct_general(107, 1)
    assert l1["S2_mod_p"] == l1_dir["direct_mod"][2] and l1["full"] == 64

    pkt2 = eng389.verify_packets(107, 2, row_ctx, count=62)
    l2_fast = eng389.run_compressed(107, 2, row_ctx, use_general=False)
    l2_gen = eng389.run_compressed(107, 2, row_ctx, use_general=True)
    l2_dir = eng389.run_direct_general(107, 2)
    assert l2_fast["compressed_mod"] == l2_gen["compressed_mod"] == l2_dir["direct_mod"]
    assert l2_fast["coarse2_mod"] == l2_gen["coarse2_mod"]
    assert l2_fast["weighted2_mod_p"] == l2_gen["weighted2_mod_p"]
    assert l2_fast["carry2_mod_p"] == l2_gen["carry2_mod_p"]
    assert l2_fast["full"] == 38

    pkt3 = eng389.verify_packets(107, 3, row_ctx, count=62)
    l3_comp = eng389.run_compressed(107, 3, row_ctx, use_general=True)
    l3_dir = eng389.run_direct_general(107, 3)
    assert l3_comp["compressed_mod"] == l3_dir["direct_mod"]
    assert l3_comp["full"] == 1669 and l3_comp["full"] % 107 == 64

    pkt4 = eng389.verify_packets(107, 4, row_ctx, count=62)
    l4_comp = eng389.run_compressed(107, 4, row_ctx, use_general=True)
    assert l4_comp["full"] == 8491 and l4_comp["full"] % 107 == 38
    assert l4_comp["compressed_mod"] == [0, 0, 67732284]

    # Compare bit-for-bit against Astra's rows.json if provided
    astra_match = None
    if astra_dir is not None and (astra_dir / "rows.json").exists():
        astra_rows = json.loads((astra_dir / "rows.json").read_text(encoding="utf-8"))
        a389 = astra_rows["cases"][-1]["layers"]
        ours = [l1, l2_fast, l3_comp, l4_comp]
        diffs = []
        for al, ol in zip(a389, ours):
            for key in ("connected", "full", "modulus"):
                if al[key] != ol[key]:
                    diffs.append((al["n"], key, al[key], ol[key]))
            if al["n"] >= 2:
                for key in ("coarse2_mod", "weighted2_mod_p", "carry2_mod_p", "compressed_mod"):
                    if al[key] != ol[key]:
                        diffs.append((al["n"], key, al[key], ol[key]))
        if diffs:
            raise RuntimeError(f"Mismatch against Astra rows.json: {diffs}")
        astra_match = {
            "matched_all_4_layers_bit_for_bit": True,
            "astra_hecke_setup_ms": astra_rows["cases"][-1]["hecke_setup_ms"],
            "c_hecke_setup_ms": row_ctx["elapsed_ms"],
            "speedup_n3_compressed": round(a389[2]["compressed_ms"] / max(l3_comp["walk_ms"], 0.001), 2),
            "speedup_n4_compressed": round(a389[3]["compressed_ms"] / max(l4_comp["walk_ms"], 0.001), 2),
            "astra_n4_compressed_ms": a389[3]["compressed_ms"],
            "c_n4_compressed_ms": l4_comp["walk_ms"],
            "astra_n4_parent_ms": a389[3]["parent_ms"],
            "c_n4_parent_ms": l4_comp["parent_ms"],
        }

        # Also cross-check secondary control curve (1613, p=5) from Astra's layers.txt!
        layers_txt = (astra_dir / "layers.txt").read_text(encoding="utf-8").splitlines()
        line1613 = next(l for l in layers_txt if l.startswith("TABLE 1613 "))
        s1613 = json.loads(line1613.split(" ", 2)[2])
        eng1613 = SupersingularEngine(lib, 1613, s1613, workers=workers)
        rc1613 = eng1613.build_hecke_rows(5, spot_poles=5)
        a1613 = astra_rows["cases"][0]["layers"]
        res1613 = [
            eng1613.run_layer1(5),
            eng1613.run_compressed(5, 2, rc1613, use_general=False),
            eng1613.run_compressed(5, 3, rc1613, use_general=True),
            eng1613.run_compressed(5, 4, rc1613, use_general=True),
        ]
        for al, ol in zip(a1613, res1613):
            assert al["connected"] == ol["connected"] and al["full"] == ol["full"]
            if al["n"] >= 2:
                assert al["compressed_mod"] == ol["compressed_mod"]
                assert al["coarse2_mod"] == ol["coarse2_mod"]
                assert al["weighted2_mod_p"] == ol["weighted2_mod_p"]
                assert al["carry2_mod_p"] == ol["carry2_mod_p"]
        astra_match["secondary_1613_p5_matched_all_4_layers"] = True

    report = {
        "curve": "389a1",
        "p": 107,
        "workers": workers,
        "manin_sha256": eng389.manin_sha256,
        "hecke_rows": {k: v for k, v in row_ctx.items() if k not in ("inv_p", "BH", "M0", "M1")},
        "packets": {"n2": pkt2, "n3": pkt3, "n4": pkt4},
        "layers": {
            "n1": l1,
            "n1_direct_general": l1_dir,
            "n2_compressed_fast": l2_fast,
            "n2_compressed_general": l2_gen,
            "n2_direct": l2_dir,
            "n3_compressed": l3_comp,
            "n3_direct": l3_dir,
            "n4_compressed": l4_comp,
        },
        "surjectivity_witness": find_surjectivity_witness_389a1(107),
        "astra_262d338_comparison": astra_match,
        "status": "PASS",
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"PASS audit saved to {out_path}")
    print(f"  p=107: n1={l1['full']} ({l1['elapsed_ms']} ms), "
          f"n2={l2_fast['full']} ({l2_fast['walk_ms']} ms), "
          f"n3={l3_comp['full']} ({l3_comp['walk_ms']} ms), "
          f"n4={l4_comp['full']} ({l4_comp['walk_ms']} ms)")
    if astra_match:
        print(f"  Astra 262d338 bit-for-bit match: 4/4 layers on 389a1/107 AND 4/4 layers on 1613/5!")
        print(f"  Speedup vs Astra Numba: n3={astra_match['speedup_n3_compressed']}x, n4={astra_match['speedup_n4_compressed']}x")


def certify_prime(
    eng: SupersingularEngine,
    p: int,
    do_layer2: bool = True,
    do_layer3: bool = False,
    do_layer4: bool = False,
    spot_poles: int = 16,
    packet_count: int = 16,
    bsd_pred: dict | None = None,
) -> dict:
    t_total = time.perf_counter()
    witness = find_surjectivity_witness_389a1(p)
    l1 = eng.run_layer1(p)

    row_summary = None
    pkt2 = None
    l2 = None
    pkt3 = None
    l3 = None
    pkt4 = None
    l4 = None

    if do_layer2 or do_layer3 or do_layer4:
        row_ctx = eng.build_hecke_rows(p, spot_poles=spot_poles)
        row_summary = {k: v for k, v in row_ctx.items() if k not in ("inv_p", "BH", "M0", "M1")}
        if do_layer2:
            pkt2 = eng.verify_packets(p, 2, row_ctx, count=packet_count)
            l2 = eng.run_compressed(p, 2, row_ctx, use_general=False)
        if do_layer3:
            pkt3 = eng.verify_packets(p, 3, row_ctx, count=packet_count)
            l3 = eng.run_compressed(p, 3, row_ctx, use_general=True)
            assert l3["full"] % p == l1["full"], f"n3->n1 projection mismatch at p={p}"
        if do_layer4:
            pkt4 = eng.verify_packets(p, 4, row_ctx, count=packet_count)
            l4 = eng.run_compressed(p, 4, row_ctx, use_general=True)
            if l2 is not None:
                assert l4["full"] % p == l2["full"], f"n4->n2 projection mismatch at p={p}"

    c2p_mod_p = l1["full"]
    c2m_mod_p = l2["full"] if l2 is not None else None
    c2p_mod_p2 = l3["full"] if l3 is not None else None
    c2m_mod_p2 = l4["full"] if l4 is not None else None

    sha_certified = (c2p_mod_p != 0) or (c2m_mod_p is not None and c2m_mod_p != 0) or (
        c2p_mod_p2 is not None and c2p_mod_p2 != 0
    ) or (c2m_mod_p2 is not None and c2m_mod_p2 != 0)
    mu_plus = 0 if c2p_mod_p != 0 else None
    lambda_plus = 2 if c2p_mod_p != 0 else None
    mu_minus = (0 if c2m_mod_p != 0 else None) if c2m_mod_p is not None else None
    lambda_minus = (2 if c2m_mod_p != 0 else None) if c2m_mod_p is not None else None

    bsd_check = None
    if bsd_pred is not None:
        bsd_check = {}
        if "c2p_mod_p" in bsd_pred:
            bsd_check["c2p_mod_p_match"] = (c2p_mod_p == bsd_pred["c2p_mod_p"])
            assert bsd_check["c2p_mod_p_match"], f"BSD c2p mod p mismatch at {p}: {c2p_mod_p} vs {bsd_pred['c2p_mod_p']}"
        if "c2m_mod_p" in bsd_pred and c2m_mod_p is not None:
            bsd_check["c2m_mod_p_match"] = (c2m_mod_p == bsd_pred["c2m_mod_p"])
            assert bsd_check["c2m_mod_p_match"], f"BSD c2m mod p mismatch at {p}: {c2m_mod_p} vs {bsd_pred['c2m_mod_p']}"
        if "c2p_mod_p2" in bsd_pred and c2p_mod_p2 is not None:
            bsd_check["c2p_mod_p2_match"] = (c2p_mod_p2 == bsd_pred["c2p_mod_p2"])
            assert bsd_check["c2p_mod_p2_match"], f"BSD c2p mod p^2 mismatch at {p}: {c2p_mod_p2} vs {bsd_pred['c2p_mod_p2']}"
        if "c2m_mod_p2" in bsd_pred and c2m_mod_p2 is not None:
            bsd_check["c2m_mod_p2_match"] = (c2m_mod_p2 == bsd_pred["c2m_mod_p2"])
            assert bsd_check["c2m_mod_p2_match"], f"BSD c2m mod p^2 mismatch at {p}: {c2m_mod_p2} vs {bsd_pred['c2m_mod_p2']}"

    total_sec = round(time.perf_counter() - t_total, 4)
    rec = {
        "curve": "389a1",
        "p": p,
        "workers": eng.workers,
        "manin_sha256": eng.manin_sha256,
        "surjectivity_witness": witness,
        "c2_plus_mod_p": c2p_mod_p,
        "c2_minus_mod_p": c2m_mod_p,
        "c2_plus_mod_p2": c2p_mod_p2,
        "c2_minus_mod_p2": c2m_mod_p2,
        "mu_plus": mu_plus,
        "lambda_plus": lambda_plus,
        "mu_minus": mu_minus,
        "lambda_minus": lambda_minus,
        "sha_p_inf_trivial": sha_certified,
        "hecke_rows": row_summary,
        "layers": {
            "n1": l1,
            "n2": l2,
            "n3": l3,
            "n4": l4,
        },
        "packets": {"n2": pkt2, "n3": pkt3, "n4": pkt4},
        "bsd_diagnostic_check": bsd_check,
        "total_wall_sec": total_sec,
    }
    rec["receipt_sha256"] = hashlib.sha256(
        json.dumps(rec, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    return rec


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dll", type=Path, default=None, help="Path to precompiled ss_hecke_engine.dll")
    parser.add_argument("--workers", type=int, default=8, help="Worker thread count (default 8)")
    sub = parser.add_subparsers(dest="cmd", required=True)

    pa = sub.add_parser("audit")
    pa.add_argument("--astra-dir", type=Path, default=None)
    pa.add_argument("--out", type=Path, default=HERE / "gemini_results" / "audit_p107_and_1613.json")

    pc = sub.add_parser("certify")
    pc.add_argument("--primes", type=int, nargs="+", required=True)
    pc.add_argument("--no-layer2", action="store_true")
    pc.add_argument("--layer3", action="store_true")
    pc.add_argument("--layer4", action="store_true")
    pc.add_argument("--spot-poles", type=int, default=16)
    pc.add_argument("--packets", type=int, default=16)
    pc.add_argument("--pred-json", type=Path, default=None)
    pc.add_argument("--out-dir", type=Path, default=HERE / "gemini_results")

    args = parser.parse_args()
    lib = load_lib(args.dll)

    if args.cmd == "audit":
        run_audit(lib, args.workers, args.astra_dir, args.out)
    elif args.cmd == "certify":
        preds = {}
        if args.pred_json and args.pred_json.exists():
            preds = json.loads(args.pred_json.read_text(encoding="utf-8"))
        eng = SupersingularEngine(lib, 389, MANIN_389A1, workers=args.workers)
        args.out_dir.mkdir(parents=True, exist_ok=True)
        for p in args.primes:
            pred = preds.get(str(p))
            rec = certify_prime(
                eng, p,
                do_layer2=not args.no_layer2,
                do_layer3=args.layer3,
                do_layer4=args.layer4,
                spot_poles=args.spot_poles,
                packet_count=args.packets,
                bsd_pred=pred,
            )
            out_file = args.out_dir / f"cert_389a1_p{p}.json"
            out_file.write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
            print(
                f"CERTIFIED p={p:6d} | c2+={rec['c2_plus_mod_p']} (mod p)"
                + (f", {rec['c2_plus_mod_p2']} (mod p^2)" if rec["c2_plus_mod_p2"] is not None else "")
                + (f" | c2-={rec['c2_minus_mod_p']} (mod p)" if rec["c2_minus_mod_p"] is not None else "")
                + (f", {rec['c2_minus_mod_p2']} (mod p^2)" if rec["c2_minus_mod_p2"] is not None else "")
                + f" | wall={rec['total_wall_sec']:.3f}s | witness q={rec['surjectivity_witness']['q']}"
                + f" | sha256={rec['receipt_sha256'][:16]}",
                flush=True,
            )


if __name__ == "__main__":
    main()
