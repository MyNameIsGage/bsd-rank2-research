"""Precompute tame-level Hecke paths and their finite-field Cauchy sums.

The binary format is little-endian throughout. Header <8sIII contains
b"BSDROWS1", the working prime, the tame level, and the number of rows.
Each row consists of 3+2*p uint16 values U,W,Binf,B[0:p],H[0:p], in that
order. Row 389 corresponds to the identity representative (projective infinity).
"""

import argparse
from array import array
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import struct
import subprocess
import sys
import tempfile
import time


def require(condition, message):
    if not condition:
        raise ValueError(message)


def little_endian_bytes(code, values):
    result = array(code, values)
    if sys.byteorder != "little":
        result.byteswap()
    return result.tobytes()


def build(p, outdir, gp):
    require(3 <= p < 65536 and all(p % q for q in range(2, math.isqrt(p)+1)),
            "expected an odd prime fitting in uint16")
    n = 389
    require(p != n, "good prime required")
    record = json.loads(Path(__file__).with_name("manin_table.json").read_bytes())
    vals = record["numerators"]
    require(record["model"] == [0, 1, 1, -2, 0] and len(vals) == n+1 and
            record["common_denominator"] == 1 and record["plus_component_period"],
            "wrong classical symbol table")
    invn = [0] + [pow(x, -1, n) for x in range(1, n)]
    invp = [0] + [pow(x, -1, p) for x in range(1, p)]
    squares = {x*x % p for x in range(1, p)}
    ap = 0
    for x in range(p):
        disc = (1 + 4*(x*x*x + x*x - 2*x)) % p
        if disc:
            ap += -1 if disc in squares else 1

    def cusp(a, b):
        previous, older = 0, 1
        sign, value = 1, 0
        while b:
            quot, remainder = divmod(a, b)
            current = quot*previous + older
            c = sign*previous % n
            value += vals[current*invn[c] % n if c else n]
            previous, older = current, previous
            sign = -sign
            a, b = b, remainder
        return value

    cent = [cusp(u, p) for u in range(p)]
    x0 = cusp(0, 1)
    # Cyclic convolution: K[s-u] = 1/(u-s), with K[0]=0.
    kernel = [invp[-j % p] for j in range(p)]
    require(array("Q").itemsize == 8 and array("H").itemsize == 2, "unexpected word sizes")
    require(p*(p-1)**2 < 1 << 64, "packed convolution digit may carry")
    packed_kernel = int.from_bytes(little_endian_bytes("Q", kernel), "little")
    samples = {}
    began = time.monotonic()
    outdir.mkdir(parents=True, exist_ok=True)
    final = outdir / f"rows_{p}.bin"
    tmp = tempfile.NamedTemporaryFile(dir=outdir, prefix=f"rows_{p}_", suffix=".tmp", delete=False)
    try:
        with tmp:
            tmp.write(struct.pack("<8sIII", b"BSDROWS1", p, n, n+1))
            for y in range(n+1):
                # v_y=[0,-1;1,y], so its oriented endpoints are 0 and -1/y.
                if y == n:
                    row = cent
                    inf = x0
                elif y == 0:
                    row = [-v for v in cent]
                    inf = -x0
                else:
                    row = [cusp(u*y-1, p*y)-cent[u] for u in range(p)]
                    inf = cusp(-p, y)-x0
                require(sum(row) + inf == ap*vals[y], f"integer Hecke row {y}")
                if y in {0, 1, 5, 73, n-1, n}:
                    for u in sorted({0, 1, p//3, p-1}):
                        samples[y, u] = row[u]
                    samples[y, p] = inf
                b = [v % p for v in row]
                packed = int.from_bytes(little_endian_bytes("Q", b), "little")
                expanded = array("Q")
                expanded.frombytes((packed * packed_kernel).to_bytes(16*p, "little"))
                if sys.byteorder != "little":
                    expanded.byteswap()
                h = [(expanded[s] + expanded[p+s]) % p for s in range(p)]
                for s in {y % p, (47*y+13) % p}:
                    direct = sum(v*invp[(u-s) % p] for u, v in enumerate(row)) % p
                    require(h[s] == direct, f"Cauchy mismatch y={y}, s={s}")
                U = sum(row) % p
                W = sum(u*v for u,v in enumerate(row)) % p
                tmp.write(little_endian_bytes("H", [U, W, inf % p] + b + h))
        if gp:
            commands = ["E=ellinit([0,1,1,-2,0]);[M,S]=msfromell(E,1);",
                        f"p={p};pinf={p};"]
            for y, u in samples:
                start, end = ("oo", "0") if y == n else ("0", ("oo" if y == 0 else f"(-1/{y})"))
                def image(x):
                    if x == "oo":
                        return "oo"
                    if u == p:
                        return f"(p*{x})"
                    return f"(({x}+{u})/p)"
                commands.append(f"print(mseval(M,S,[{image(start)},{image(end)}]));")
            commands.append("quit")
            run = subprocess.run([str(gp), "-fq"], input="\n".join(commands)+"\n", text=True,
                                 capture_output=True, check=True, timeout=20)
            results = list(map(int, run.stdout.split()))
            require(results == list(samples.values()), f"GP individual path discrepancy: {run.stderr}")
        size = 20+(n+1)*(3+2*p)*2
        require(os.path.getsize(tmp.name) == size, "unexpected cache size")
        os.replace(tmp.name, final)
    finally:
        if os.path.exists(tmp.name):
            os.unlink(tmp.name)
    print(f"p={p} a_p={ap} rows={n+1} elapsed_s={time.monotonic()-began:.3f} "
          f"bytes={size} sha256={hashlib.sha256(final.read_bytes()).hexdigest()} "
          f"gp_spots={len(samples) if gp else 0}", flush=True)


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("primes", type=int, nargs="+")
    args.add_argument("--gp", type=Path)
    args.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent)
    options = args.parse_args()
    print(f"Python {platform.python_version()}", flush=True)
    for prime in options.primes:
        build(prime, options.outdir, options.gp)
