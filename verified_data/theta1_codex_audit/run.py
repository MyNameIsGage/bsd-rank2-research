"""Evaluate the supersingular first layer of 389a1 in the gamma=1+p convention."""
import argparse
import ast
import csv
import ctypes
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
INT = ctypes.c_int


def replay_gp(executable):
    for program, receipt in (("census.gp", "primes.txt"),
                             ("generate_manin.gp", "manin_connected.txt"),
                             ("reference_107.gp", "reference_107.txt")):
        proc = subprocess.run([executable, "-fq", str(HERE / program)], input="",
                              capture_output=True, text=True, check=True)
        if proc.stderr.strip() or proc.stdout.splitlines() != (HERE / receipt).read_text().splitlines():
            raise ValueError(f"GP replay failed for {program}: {proc.stderr}")
        print(f"GP reproduced {receipt}", flush=True)


def build(directory):
    cc = os.environ.get("BSD_CC") or shutil.which("clang") or shutil.which("cc")
    if not cc and os.name == "nt":
        cc = Path.home() / "Documents/Codex/2026-11-27/g/work/leanenv/lean-4.36.0-windows/bin/clang.exe"
    if not cc:
        raise ValueError("set BSD_CC to a C11 compiler (Clang on Windows)")
    library = directory / ("theta1.dll" if os.name == "nt" else "theta1.so")
    flags = ["-O3", "-std=c11", "-shared", "-Wall", "-Wextra"]
    if os.name == "nt":
        flags += ["--target=x86_64-w64-windows-gnu", "-ffreestanding", "-nostdlib",
                  "-fuse-ld=lld", "-Wl,--entry,dll_entry"]
    else:
        flags.append("-fPIC")
    subprocess.run([cc, *flags, str(HERE / "theta1.c"), "-o", str(library)], check=True)
    native = ctypes.CDLL(str(library))
    native.evaluate.argtypes = [ctypes.c_uint] * 3 + [ctypes.POINTER(INT)] * 2
    native.evaluate.restype = INT
    return native


def histogram(native, table, p, workers):
    half = (p - 1) // 2
    pieces = min(workers, half)

    def chunk(i):
        first = 1 + half * i // pieces
        last = half * (i + 1) // pieces
        bins = (INT * p)()
        if native.evaluate(p, first, last, table, bins):
            raise ValueError(f"p={p}, rows {first}..{last}: unit walk failed")
        return list(bins)

    with ThreadPoolExecutor(max_workers=pieces) as pool:
        return list(map(sum, zip(*pool.map(chunk, range(pieces)))))


def summarize(p, bins):
    s0, s1, s2, s3 = (sum(h * math.comb(j, k) for j, h in enumerate(bins))
                      for k in range(4))
    center = (pow(389, p-1, p*p) - 1) // p
    if s0 != 0 or s1 % p:
        raise ValueError(f"p={p}: augmentation or first moment failed")
    if any(h != bins[(center-j) % p] for j, h in enumerate(bins)):
        raise ValueError(f"p={p}: exact Fricke reflection failed")
    if (2*s3 - (center-2)*s2) % p:
        raise ValueError(f"p={p}: cubic Fricke relation failed")
    connected = -s2 % p
    full = connected * pow(2, -1, p) % p
    if p == 107:
        reference = dict(line.split("=", 1) for line in
                         (HERE / "reference_107.txt").read_text().splitlines())
        if bins != ast.literal_eval(reference["connected_bins"]):
            raise ValueError("native bins differ from the 107 direct GP reference")
        if (connected, full) != (21, 64):
            raise ValueError("107 signed period benchmarks failed")
    encoded = (",".join(map(str, bins)) + "\n").encode("ascii")
    return dict(p=p, c2_plus_connected_mod_p=connected, c2_plus_full_mod_p=full,
                units=p*(p-1), theta_binomial_moments=[s0, s1, s2, s3],
                fricke_center=center, connected_bins_sha256=hashlib.sha256(encoded).hexdigest())


def write_results(folder, rows):
    # Each invocation publishes results only after all requested primes pass.
    folder.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=folder) as temporary:
        tmp = Path(temporary)
        keys = ("p", "c2_plus_connected_mod_p", "c2_plus_full_mod_p")
        with (tmp / "results.csv").open("w", newline="", encoding="ascii") as stream:
            writer = csv.DictWriter(stream, fieldnames=keys, extrasaction="ignore", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        (tmp / "moments.json").write_text(json.dumps(rows, indent=2) + "\n", encoding="ascii")
        for name in ("moments.json", "results.csv"):
            (tmp / name).replace(folder / name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--primes", type=int, nargs="+", help="census primes (default 107)")
    selection.add_argument("--all", action="store_true", help="107, then the remaining 16")
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--gp", help="replay census, Manin table and direct 107 bins using this gp executable")
    parser.add_argument("--out", type=Path, help="write results.csv and moments.json here")
    args = parser.parse_args()
    if not 1 <= args.workers <= 64:
        parser.error("--workers must be in 1..64")
    if args.gp:
        replay_gp(args.gp)
    manifest = list(map(int, (HERE / "primes.txt").read_text().split()))
    if len(manifest) != 17 or sorted(set(manifest)) != manifest or manifest[0] != 107:
        raise ValueError("unexpected supersingular manifest")
    targets = manifest if args.all else args.primes or [107]
    if len(set(targets)) != len(targets) or set(targets) - set(manifest):
        parser.error("choose distinct primes from primes.txt")
    values = list(map(int, (HERE / "manin_connected.txt").read_text().split()))
    if len(values) != 390 or max(map(abs, values)) > 2:
        raise ValueError("unexpected connected Manin table")
    table = (INT * len(values))(*values)
    rows = []
    with tempfile.TemporaryDirectory() as temporary:
        native = build(Path(temporary))
        try:
            for p in dict.fromkeys([107, *targets]):
                row = summarize(p, histogram(native, table, p, args.workers))
                print(f"p={p}  connected={row['c2_plus_connected_mod_p']}  "
                      f"full={row['c2_plus_full_mod_p']}", flush=True)
                if p in targets:
                    rows.append(row)
        finally:
            if os.name == "nt":
                import _ctypes
                _ctypes.FreeLibrary(native._handle)
    if args.out:
        write_results(args.out, rows)


if __name__ == "__main__":
    main()
