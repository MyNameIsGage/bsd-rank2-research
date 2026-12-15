#!/usr/bin/env python3
"""
Fetch smallest-conductor rank-2 and rank-3 Cremona elliptic curves with good ordinary
anomalous primes p in {3, 5, 7, 11, 13} and p \nmid Tam(E).

Reads John Cremona's official ecdata tables (allgens + allbsd) from GitHub and caches
the extracted candidates in candidates.json for reproducible offline PARI/GP runs.
"""
from __future__ import annotations

import argparse
import json
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAW_BASE = "https://raw.githubusercontent.com/JohnCremona/ecdata/master"
PRIMES = [3, 5, 7, 11, 13]

# Conductor blocks in Cremona ecdata
BLOCKS_R2 = ["00000-09999"]
BLOCKS_R3 = [
    "00000-09999",
    "10000-19999",
    "20000-29999",
    "30000-39999",
    "40000-49999",
    "50000-59999",
    "60000-69999",
    "70000-79999",
    "80000-89999",
    "90000-99999",
    "100000-109999",
    "110000-119999",
    "120000-129999",
    "130000-139999",
    "140000-149999",
    "150000-159999",
    "160000-169999",
    "170000-179999",
    "180000-189999",
    "190000-199999",
]


def fetch_lines(relpath: str, cache_dir: Path | None = None) -> list[str]:
    if cache_dir is not None:
        p = cache_dir / relpath.replace("/", "_")
        if p.exists():
            return p.read_text(encoding="ascii").splitlines()
    url = f"{RAW_BASE}/{relpath}"
    req = urllib.request.Request(url, headers={"User-Agent": "bsd-rank2-research-exp8"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        text = resp.read().decode("ascii")
    if cache_dir is not None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        (cache_dir / relpath.replace("/", "_")).write_text(text, encoding="ascii")
    return text.splitlines()


def count_points_fp(ainvs: list[int], p: int) -> int:
    """Exact #E(F_p) by direct enumeration (p <= 13)."""
    a1, a2, a3, a4, a6 = [a % p for a in ainvs]
    pts = 1  # point at infinity
    for x in range(p):
        rhs = (x * x * x + a2 * x * x + a4 * x + a6) % p
        b = (a1 * x + a3) % p
        # Count y in F_p with y^2 + b*y == rhs (mod p)
        # Since p is odd, (2y + b)^2 == 4*rhs + b^2 (mod p)
        disc = (4 * rhs + b * b) % p
        if disc == 0:
            pts += 1
        elif pow(disc, (p - 1) // 2, p) == 1:
            pts += 2
    return pts


def parse_proj_point(tok: str) -> list[str]:
    """Convert Cremona projective point '[X:Y:Z]' to affine '[X/Z, Y/Z]' rational strings."""
    inner = tok.strip()[1:-1]
    xs, ys, zs = inner.split(":")
    X, Y, Z = int(xs), int(ys), int(zs)
    if Z == 1:
        return [str(X), str(Y)]
    from math import gcd

    def frac(num: int, den: int) -> str:
        if den < 0:
            num, den = -num, -den
        g = gcd(abs(num), den)
        num //= g
        den //= g
        return str(num) if den == 1 else f"{num}/{den}"

    return [frac(X, Z), frac(Y, Z)]


def parse_block(blk: str, target_ranks: set[int], cache_dir: Path | None) -> list[dict]:
    bsd_lines = fetch_lines(f"allbsd/allbsd.{blk}", cache_dir)
    gen_lines = fetch_lines(f"allgens/allgens.{blk}", cache_dir)

    bsd_map: dict[str, dict] = {}
    for line in bsd_lines:
        parts = line.split()
        if len(parts) < 11:
            continue
        if parts[2] != "1":
            continue  # optimal / first curve in each isogeny class
        rk = int(parts[4])
        if rk not in target_ranks:
            continue
        lbl = f"{parts[0]}{parts[1]}{parts[2]}"
        bsd_map[lbl] = {
            "label": lbl,
            "conductor": int(parts[0]),
            "rank": rk,
            "tors": int(parts[5]),
            "tam": int(parts[6]),
            "sha_an": int(round(float(parts[10]))),
        }

    records = []
    for line in gen_lines:
        parts = line.split()
        if len(parts) < 6:
            continue
        lbl = f"{parts[0]}{parts[1]}{parts[2]}"
        if lbl not in bsd_map:
            continue
        info = bsd_map[lbl]
        ainvs = [int(v) for v in parts[3].strip()[1:-1].split(",")]
        rk = int(parts[4])
        assert rk == info["rank"], f"Rank mismatch on {lbl}"
        # allgens format: N class num ainvs rank [tors_struct] gen1 ... gen_r [tors_gens...]
        gen_tokens = parts[6 : 6 + rk]
        gens = [parse_proj_point(tok) for tok in gen_tokens]
        rec = dict(info)
        rec["ainvs"] = ainvs
        rec["gens"] = gens
        records.append(rec)
    return records


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r2-per-prime", type=int, default=25)
    ap.add_argument("--r3-per-prime", type=int, default=12)
    ap.add_argument("--cache", type=Path, default=None)
    args = ap.parse_args()

    selected: dict[tuple[int, int], list[dict]] = {
        (rk, p): [] for rk in (2, 3) for p in PRIMES
    }
    excluded_tam: list[dict] = []

    def need_more(rk: int) -> bool:
        cap = args.r2_per_prime if rk == 2 else args.r3_per_prime
        return any(len(selected[(rk, p)]) < cap for p in PRIMES)

    for blk in BLOCKS_R3:
        ranks_needed = set()
        if blk in BLOCKS_R2 and need_more(2):
            ranks_needed.add(2)
        if need_more(3):
            ranks_needed.add(3)
        if not ranks_needed:
            break
        recs = parse_block(blk, ranks_needed, args.cache)
        print(f"Scanned block {blk}: {len(recs)} curves for ranks {sorted(ranks_needed)}")
        for rec in recs:
            rk = rec["rank"]
            cap = args.r2_per_prime if rk == 2 else args.r3_per_prime
            N = rec["conductor"]
            for p in PRIMES:
                if len(selected[(rk, p)]) >= cap:
                    continue
                if N % p == 0:
                    continue
                m = count_points_fp(rec["ainvs"], p)
                ap_val = p + 1 - m
                # Good ordinary anomalous: a_p == 1 (mod p) and p \nmid a_p (automatic since 1 != 0 mod p)
                if ap_val % p != 1:
                    continue
                if rec["tam"] % p == 0:
                    excluded_tam.append(
                        {
                            "label": rec["label"],
                            "conductor": N,
                            "rank": rk,
                            "p": p,
                            "m": m,
                            "ap": ap_val,
                            "tam": rec["tam"],
                            "reason": "p_divides_tam",
                        }
                    )
                    continue
                item = dict(rec)
                item["p"] = p
                item["m"] = m
                item["ap"] = ap_val
                selected[(rk, p)].append(item)

        counts_r2 = {p: len(selected[(2, p)]) for p in PRIMES}
        counts_r3 = {p: len(selected[(3, p)]) for p in PRIMES}
        print(f"  progress r2={counts_r2}  r3={counts_r3}")
        if not need_more(2) and not need_more(3):
            break

    all_rows = []
    for rk in (2, 3):
        for p in PRIMES:
            all_rows.extend(selected[(rk, p)])
    all_rows.sort(key=lambda r: (r["rank"], r["p"], r["conductor"], r["label"]))

    out_json = HERE / "candidates.json"
    payload = {
        "primes": PRIMES,
        "r2_per_prime_target": args.r2_per_prime,
        "r3_per_prime_target": args.r3_per_prime,
        "counts": {
            f"r{rk}_p{p}": len(selected[(rk, p)]) for rk in (2, 3) for p in PRIMES
        },
        "total_candidates": len(all_rows),
        "excluded_tam_count": len(excluded_tam),
        "candidates": all_rows,
        "excluded_tam": excluded_tam,
    }
    out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_json} ({len(all_rows)} candidates, {len(excluded_tam)} p|Tam skipped)")


if __name__ == "__main__":
    main()
