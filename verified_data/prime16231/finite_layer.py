"""Compute the complete ordinary second layer for 389a1 at p=16231.

Run with --pilot for a timing sample or --output FILE for the complete receipt.
Python prepares the exact table, native code expands continued fractions, and
each thread owns a disjoint range and its own signed integer histogram.
"""
import argparse
import concurrent.futures
import ctypes
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
P = 16231
LEVEL = 389
I32 = ctypes.c_int32
I64 = ctypes.c_int64
I8 = ctypes.c_int8


def compile_native(directory, source="finite_layer.c"):
    clang = os.environ.get("BSD_CC") or shutil.which("clang") or shutil.which("cc")
    if not clang and os.name == "nt":
        clang = str(Path.home() / "Documents/Codex/2026-11-27/g/work/leanenv"
                    / "lean-4.36.0-windows/bin/clang.exe")
    lib = Path(directory) / ("layer.dll" if os.name == "nt" else "layer.so")
    flags = ["-O3", "-shared"]
    if os.name == "nt":
        flags += ["--target=x86_64-w64-windows-gnu", "-ffreestanding",
                  "-nostdlib", "-fuse-ld=lld", "-Wl,--entry,layer_dll_main"]
    else:
        flags += ["-fPIC"]
    command = [clang, *flags, str(HERE / source), "-o", str(lib)]
    subprocess.run(command, check=True)
    version = subprocess.check_output([clang, "--version"], text=True).splitlines()[0]
    return lib, command, version


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not 1 <= args.workers <= 32:
        parser.error("workers must be in 1..32")
    if not args.pilot and not args.output:
        parser.error("provide --output for the full histogram")
    table_bytes = (HERE / "manin_table.json").read_bytes()
    table = json.loads(table_bytes)
    assert table["model"] == [0, 1, 1, -2, 0] and table["common_denominator"] == 1
    vals = table["numerators"]
    assert len(vals) == 390 and all(vals[t] == vals[-t % LEVEL] for t in range(LEVEL))
    inv_n = [0] + [pow(t, -1, LEVEL) for t in range(1, LEVEL)]
    edges = (I8 * (LEVEL**2))(*[vals[d*inv_n[c] % LEVEL] if c else vals[LEVEL]
                                for c in range(LEVEL) for d in range(LEVEL)])
    inverse = (I32 * P)(0, *[pow(t, -1, P) for t in range(1, P)])
    teich = (I32 * P)(0, *[(pow(t, P, P**2)-t)//P for t in range(1, P)])
    total = (P*P-1)//2
    count = min(1_000_000, total) if args.pilot else total
    workers = args.workers
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as directory:
        lib, command, version = compile_native(directory)
        kernel = ctypes.CDLL(str(lib)).accumulate_layer
        kernel.restype = None
        kernel.argtypes = [ctypes.c_uint32]*3 + [ctypes.POINTER(I8),
                          ctypes.POINTER(I32), ctypes.POINTER(I32), ctypes.POINTER(I64)]
        def worker(i):
            left, right = 1+count*i//workers, 1+count*(i+1)//workers
            histogram = (I64*P)()
            kernel(left, right, P, edges, inverse, teich, histogram)
            return list(histogram)

        start = time.perf_counter()
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            lists = list(pool.map(worker, range(workers)))
        hist = [sum(row) for row in zip(*lists)]
        elapsed = time.perf_counter() - start
        record = dict(p=P, layer=2, half_numerators=count, full=not args.pilot,
                      workers=workers, elapsed_seconds=elapsed,
                      python=platform.python_version(), compiler=version, command=command,
                      table_sha256=hashlib.sha256(table_bytes).hexdigest())
        if not args.pilot:
            # At this layer the stabilization correction at a/p is independent
            # of j. Its contribution mod p vanishes through degree p-2.
            factor = pow(2*128**2, -1, P)
            record["coefficients_mod_p"] = [
                sum(math.comb(j,k)*v for j,v in enumerate(hist))*factor % P
                for k in range(9)]
            record["full_period_multiplier_mod_p"] = factor
            record["full_unit_classes"] = (P-1)*P
            record["component_period_unstabilized_sums_by_j"] = hist
        if args.output:
            args.output.write_text(json.dumps(record, separators=(",", ":"))+"\n", encoding="utf8")
        print({k: v for k,v in record.items() if k not in
               ("component_period_unstabilized_sums_by_j","command")})


if __name__ == "__main__":
    main()
