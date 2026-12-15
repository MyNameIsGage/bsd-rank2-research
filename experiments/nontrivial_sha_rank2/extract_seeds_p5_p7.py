#!/usr/bin/env python3
"""Fetch top p=5 and p=7 Tamagawa-drop seeds from Cremona allbsd (N < 100,000)."""
import collections
import concurrent.futures
import urllib.request
from pathlib import Path

BASE = "https://raw.githubusercontent.com/JohnCremona/ecdata/master/allbsd"
FILES = [f"allbsd.{k:05d}-{k+9999:05d}" for k in range(0, 100000, 10000)]


def vp(n: int, p: int) -> int:
    v = 0
    while n > 0 and n % p == 0:
        v += 1
        n //= p
    return v


def fetch_file(fn: str):
    classes = collections.defaultdict(list)
    with urllib.request.urlopen(f"{BASE}/{fn}", timeout=30) as r:
        for line in r:
            parts = line.decode().split()
            if len(parts) < 11:
                continue
            N = int(parts[0])
            classes[(N, parts[1])].append(
                (int(parts[2]), parts[3], int(parts[4]), int(parts[5]), int(parts[6]), int(round(float(parts[10]))))
            )
    return classes


def main():
    classes = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for d in ex.map(fetch_file, FILES):
            classes.update(d)

    entries = []
    for p, min_drop, lim in [(5, 3, 60), (7, 3, 40)]:
        found = []
        for (N, cls), rows in classes.items():
            if N % p == 0:
                continue
            vps = [vp(r[4], p) for r in rows]
            drop = max(vps) - min(vps)
            if drop >= min_drop:
                found.append((drop, N, cls, rows[0][1], rows[0][2], [r[4] for r in rows], [r[5] for r in rows]))
        found.sort(key=lambda x: (-x[0], x[1]))
        print(f"p={p}: {len(found)} classes with Tamagawa drop >= {p}^{min_drop} (N<100k); taking {min(lim, len(found))}")
        for item in found[:8]:
            print(" ", item)
        for drop, N, cls, ainvs, rk, tams, shas in found[:lim]:
            entries.append(f'  ["{N}{cls}", {ainvs}, {p}, {drop}]')

    out_gp = Path(__file__).resolve().parent / "seeds_p5_p7.gp"
    out_gp.write_text("{\nSEEDS = [\n" + ",\n".join(entries) + "\n];\n}\n", encoding="utf-8")
    print(f"Wrote {len(entries)} seeds to {out_gp}")


if __name__ == "__main__":
    main()
