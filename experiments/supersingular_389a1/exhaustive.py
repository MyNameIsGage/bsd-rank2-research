"""Optional independent full p^5 audit. No Hecke rows, parent level or height inputs."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from numba import njit

P = 107
N = 389
H = P**4
D = P*H
STEP = (1+P)**2


@njit(nogil=True)
def nearest(x, d, table):
    # Follow a signed nearest-integer continued fraction. Keep only bottom
    # rows of consecutive convergents modulo N and make each edge det +1.
    pen, last, sign, total = 1, 0, 1, 0
    while d:
        q, r = divmod(x, d)
        if 2*abs(r) > abs(d):
            q += 1
            r -= d
        cur = (pen + q*last) % N
        total += table[(sign*last) % N, cur]
        sign = -sign
        pen, last = last, cur
        x, d = d, r
    return total


@njit(nogil=True)
def block(x, count, table):
    z, l, q = 0, 0, 0
    for i in range(count):
        v = nearest(x, D, table)
        j = (2*i) % H
        z += v
        l += j*v
        q += (j*(j-1)//2 % H)*v
        x = x*STEP % D
    return z, l, q, x


def audit(lo, hi):
    line = next(l for l in Path("layers.txt").read_text().splitlines() if l.startswith("TABLE 389 "))
    s = np.array(json.loads(line.split(" ",2)[2]), dtype=np.int64)
    table = np.full((N,N), s[-1], dtype=np.int64)
    for c in range(1,N):
        table[c] = s[np.arange(N)*pow(c,-1,N) % N]
    block(1, 5, table)
    t = perf_counter()
    out = []
    with ThreadPoolExecutor(max_workers=14) as pool:
        jobs = {}
        for r in range(lo, hi):
            x = pow(r,H,D)
            jobs[r] = (x, pool.submit(block, x, H, table))
        for r, (x, f) in jobs.items():
            z, l, q, end = f.result()
            if x != end or x % P != r:
                raise RuntimeError("cycle failure")
            out.append([r, z, l, q])
    info = dict(seconds=round(perf_counter()-t, 4), rows=out)
    print(lo, hi, info["seconds"], flush=True)
    Path(f"part{lo}.json").write_text(json.dumps(info))


def merge():
    parts = [json.loads(Path(f"part{lo}.json").read_text()) for lo in range(1,54,14)]
    rows = [r for part in parts for r in part["rows"]]
    if [r[0] for r in rows] != list(range(1,54)):
        raise ValueError("incomplete coverage")
    values = [2*sum(r[i] for r in rows) for i in (1,2,3)]
    raw = [v % H for v in values]
    fast = json.loads(Path("rows.json").read_text())["cases"][-1]["layers"][-1]
    if values[0] != 0 or raw != fast["compressed_mod"] or raw[2] % P**2:
        raise ValueError((values, raw, fast))
    info = dict(units=2*len(rows)*H, paired_paths=len(rows)*H, threads=14,
                seconds=sum(a["seconds"] for a in parts), raw_mod_p4=raw,
                connected=(-raw[2]//P**2) % P**2, full=(-raw[2]//P**2 * pow(2,-1,P**2)) % P**2,
                columns=["r","S0_half","S1_half","S2_half_with_weights_reduced_mod_p4"], parts=parts)
    print("PASS full p^5 replay", raw, info["full"], info["seconds"])
    Path("exhaustive.json").write_text(json.dumps(info, indent=2)+"\n")


if __name__ == "__main__":
    if sys.argv[1:] == ["merge"]:
        merge()
    else:
        audit(*map(int, sys.argv[1:]))
