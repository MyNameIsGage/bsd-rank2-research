"""theta_1-only evaluator of Pollack's c_2^+ (mod p) for 389a1 at supersingular primes.

Layer n = 1 of the signed reduction in synthesis/signed_c2_p107.md:
    theta_1 = sum_{b in (Z/p^2)^*} lambda(b/p^2) (1+T)^{j(b)},   <b> = (1+p)^{j(b)},
    theta_1 == -L^+  (mod omega_1),   omega_1 = (1+T)^p - 1 == T^p (mod p).
So for k < p:  c_k^+ == -sum_j C(j,k) hist[j]  (mod p), with hist[j] the bin sums.
lambda is the repo's plus symbol for oo -> x (connected period, prime16231/manin_table.json);
the full real period is twice that, so c^+(full) = c^+(connected)/2.

    python -B theta1.py --primes 107 599 ... --gp GP.exe --out results.json

Gates per prime (assertions): S_0 = sum hist = 0 exactly; S_1 == 0 mod p;
C-kernel symbol and bin index checked against mseval and pow() on sampled b (--gp).
"""
import argparse
import concurrent.futures
import ctypes
import hashlib
import json
import math
import os
import platform
import random
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
TABLE = HERE.parent / "prime16231" / "manin_table.json"
LEVEL = 389
I8, I32, I64, U64 = ctypes.c_int8, ctypes.c_int32, ctypes.c_int64, ctypes.c_uint64


def compile_native(directory):
    cc = os.environ.get("BSD_CC") or shutil.which("clang") or shutil.which("cc")
    if not cc and os.name == "nt":
        cc = str(Path.home() / "Documents/Codex/2026-11-27/g/work/leanenv"
                 / "lean-4.36.0-windows/bin/clang.exe")
    lib = Path(directory) / ("theta1.dll" if os.name == "nt" else "theta1.so")
    flags = ["-O3", "-shared"]
    if os.name == "nt":
        flags += ["--target=x86_64-w64-windows-gnu", "-ffreestanding", "-nostdlib",
                  "-fuse-ld=lld", "-Wl,--entry,theta1_dll_main"]
    else:
        flags += ["-fPIC"]
    cmd = [cc, *flags, str(HERE / "theta1.c"), "-o", str(lib)]
    subprocess.run(cmd, check=True)
    version = subprocess.check_output([cc, "--version"], text=True).splitlines()[0]
    return lib, version


def load_edges():
    raw = TABLE.read_bytes()
    t = json.loads(raw)
    assert t["model"] == [0, 1, 1, -2, 0] and t["common_denominator"] == 1
    vals = t["numerators"]
    assert len(vals) == LEVEL + 1
    assert all(-128 <= v <= 127 for v in vals), "table must fit int8"
    assert all(vals[x] == vals[-x % LEVEL] for x in range(LEVEL)), "plus table must be even"
    g = 0
    for v in vals:
        g = math.gcd(g, v)
    inv = [0] + [pow(x, -1, LEVEL) for x in range(1, LEVEL)]
    edges = (I8 * (LEVEL * LEVEL))(*[vals[d * inv[c] % LEVEL] if c else vals[LEVEL]
                                     for c in range(LEVEL) for d in range(LEVEL)])
    return edges, hashlib.sha256(raw).hexdigest(), g


def gp_mseval(gp, fracs):
    script = ("E=ellinit([0,1,1,-2,0]);[M,phi]=msfromell(E,1);"
              "print(apply(x->mseval(M,phi,[oo,x]),[" +
              ",".join(f"{a}/{b}" for a, b in fracs) + "]));quit\n")
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "s.gp"
        f.write_text(script)
        out = subprocess.run([gp, "-fq", "-s", "200000000", str(f)],
                             capture_output=True, text=True, check=True).stdout
    return json.loads(out.strip().replace(" ", ""))


class Kernel:
    def __init__(self, lib):
        dll = ctypes.CDLL(str(lib))
        self.bins = dll.theta1_bins
        self.bins.restype = None
        self.bins.argtypes = [U64, U64, U64, ctypes.POINTER(I8), ctypes.POINTER(I32),
                              ctypes.POINTER(I32), ctypes.POINTER(I64)]
        self.one = dll.lambda_one
        self.one.restype = I64
        self.one.argtypes = [U64, U64, ctypes.POINTER(I8)]


def run_prime(K, edges, p, workers, gp, rng):
    assert p > 3 and all(p % d for d in range(2, int(p ** 0.5) + 1))
    m = p * p
    negq = (I32 * p)(0, *[(-((pow(a, p - 1, m) - 1) // p)) % p for a in range(1, p)])
    inv = (I32 * p)(0, *[pow(a, -1, p) for a in range(1, p)])
    half = (m - 1) // 2
    pieces = max(1, min(8 * workers, half // 100000))
    bounds = [1 + half * i // pieces for i in range(pieces + 1)]
    assert bounds[0] == 1 and bounds[-1] == half + 1

    def work(i):
        h = (I64 * p)()
        K.bins(bounds[i], bounds[i + 1], p, edges, negq, inv, h)
        return list(h)

    t0 = time.perf_counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(work, range(pieces)))
    hist = [sum(col) for col in zip(*parts)]
    elapsed = time.perf_counter() - t0

    S = [sum(math.comb(j, k) * v for j, v in enumerate(hist)) for k in range(4)]
    assert S[0] == 0, f"S_0 = {S[0]} must vanish exactly (L(E,1) = 0)"
    assert S[1] % p == 0, "S_1 must vanish mod p"
    c = [(-s) % p for s in S]                      # c_k^+ mod p, connected period
    inv2 = pow(2, -1, p)

    # --- spot checks of the compiled kernel on sampled b (symbol, bin, symmetry) ---
    samples = []
    while len(samples) < 150:
        b = rng.randrange(1, m)
        if b % p:
            samples.append(b)
    checks = {"samples": len(samples)}
    sym = [K.one(b, m, edges) for b in samples]
    assert all(K.one(m - b, m, edges) == v for b, v in zip(samples, sym)), "lambda even"
    for b in samples:                               # j(-b) = j(b), <b> = b^(1-p) mod p^2
        jb = (negq[b % p] + (b // p) * inv[b % p]) % p
        jm = (negq[(m - b) % p] + ((m - b) // p) * inv[(m - b) % p]) % p
        assert jb == jm and pow(1 + p, jb, m) == pow(b, 1 - p, m)
    for b, v in zip(samples, sym):                  # run the bin kernel itself on [b, b+1)
        if b > half:
            continue
        h = (I64 * p)()
        K.bins(b, b + 1, p, edges, negq, inv, h)
        nz = [(j, x) for j, x in enumerate(h) if x]
        assert (nz == [] and v == 0) or (len(nz) == 1 and nz[0][1] == 2 * v), (b, nz, v)
        if nz:
            assert pow(1 + p, nz[0][0], m) == pow(b, 1 - p, m), "kernel bin index"
    if gp:
        ref = gp_mseval(gp, [(b, m) for b in samples])
        assert ref == sym, "C symbol vs mseval mismatch"
        checks["c_symbol_vs_mseval"] = "match"
    return {
        "p": p, "layer": 1, "denominator": m, "half_numerators": half, "workers": workers,
        "elapsed_seconds": round(elapsed, 3),
        "S0": S[0], "S1_mod_p": S[1] % p,
        "c_plus_mod_p_connected": c,
        "c2_plus_connected": c[2], "c2_plus_full": c[2] * inv2 % p,
        "c3_plus_connected": c[3],
        "c2_plus_unit": c[2] != 0,
        "hist_sha256": hashlib.sha256(json.dumps(hist).encode()).hexdigest(),
        "hist": hist if p <= 3000 else None,
        "checks": checks,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--primes", type=int, nargs="+", required=True)
    ap.add_argument("--workers", type=int, default=24)
    ap.add_argument("--gp")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    edges, sha, g = load_edges()
    rng = random.Random(20261202)
    rec = {"curve": "389a1 [0,1,1,-2,0]", "table_sha256": sha, "table_gcd": g,
           "python": platform.python_version(), "normalization":
           "lambda = mseval(msfromell(E,1),[oo,x]) (connected); full period = connected/2",
           "results": []}
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as d:
        lib, version = compile_native(d)
        rec["compiler"] = version
        K = Kernel(lib)
        for p in args.primes:
            r = run_prime(K, edges, p, args.workers, args.gp, rng)
            rec["results"].append(r)
            print(f"p={p:6d}  c2+ = {r['c2_plus_connected']:6d} (connected)  "
                  f"{r['c2_plus_full']:6d} (full)  unit={r['c2_plus_unit']}  "
                  f"c0..c3={r['c_plus_mod_p_connected']}  S1modp={r['S1_mod_p']}  "
                  f"{r['elapsed_seconds']}s", flush=True)
    if args.out:
        args.out.write_text(json.dumps(rec, separators=(",", ":")) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
