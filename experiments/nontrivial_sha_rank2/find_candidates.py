#!/usr/bin/env python3
"""Scan John Cremona's official ecdata/allbsd tables on GitHub for all rank-2 curves with Sha_an > 1."""
from __future__ import annotations

import concurrent.futures
import json
import urllib.request
from pathlib import Path

BASE = "https://raw.githubusercontent.com/JohnCremona/ecdata/master/allbsd"
GENS_BASE = "https://raw.githubusercontent.com/JohnCremona/ecdata/master/allgens"


def is_squarefree(n: int) -> bool:
    d = 2
    t = n
    while d * d <= t:
        if t % d == 0:
            t //= d
            if t % d == 0:
                return False
        d += 1
    return True


def list_files() -> list[str]:
    url = "https://api.github.com/repos/JohnCremona/ecdata/contents/allbsd"
    req = urllib.request.Request(url, headers={"User-Agent": "bsd-rank2-research"})
    with urllib.request.urlopen(req, timeout=20) as r:
        items = json.loads(r.read().decode())
    names = [it["name"] for it in items if it["name"].startswith("allbsd.")]
    # sort numerically by starting conductor
    names.sort(key=lambda s: int(s.split(".")[1].split("-")[0]))
    return names


def scan_one(fname: str) -> list[dict]:
    url = f"{BASE}/{fname}"
    req = urllib.request.Request(url, headers={"User-Agent": "bsd-rank2-research"})
    hits = []
    with urllib.request.urlopen(req, timeout=60) as r:
        for raw_line in r:
            parts = raw_line.decode("ascii").split()
            if len(parts) < 11:
                continue
            if parts[4] != "2":
                continue
            sha = int(round(float(parts[10])))
            if sha > 1:
                N = int(parts[0])
                hits.append(
                    {
                        "label": f"{N}{parts[1]}{parts[2]}",
                        "conductor": N,
                        "isogeny_class": parts[1],
                        "curve_num": int(parts[2]),
                        "ainvs": parts[3],
                        "rank": 2,
                        "tors": int(parts[5]),
                        "tam": int(parts[6]),
                        "omega": parts[7],
                        "L_lead": parts[8],
                        "reg": parts[9],
                        "sha_an": sha,
                        "squarefree": is_squarefree(N),
                        "source_file": fname,
                    }
                )
    return hits


def main():
    files = list_files()
    print(f"Scanning {len(files)} Cremona allbsd files ({files[0]} .. {files[-1]})...")
    all_hits = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for fname, hits in zip(files, ex.map(scan_one, files)):
            if hits:
                all_hits.extend(hits)
    all_hits.sort(key=lambda h: (h["sha_an"], h["conductor"], h["label"]))

    by_sha: dict[int, list[dict]] = {}
    for h in all_hits:
        by_sha.setdefault(h["sha_an"], []).append(h)

    print(f"Total rank-2 curves with Sha_an > 1 in Cremona (N < 500,000): {len(all_hits)}")
    for sha in sorted(by_sha):
        rows = by_sha[sha]
        sqf_rows = [r for r in rows if r["squarefree"]]
        print(f"\n=== Sha_an = {sha}: {len(rows)} total ({len(sqf_rows)} squarefree) ===")
        for r in rows[:10]:
            print(
                f"  {r['label']:11s} N={r['conductor']:7d} sqf={str(r['squarefree']):5s} "
                f"tam={r['tam']:3d} tors={r['tors']} ainvs={r['ainvs']}"
            )
        if sqf_rows and not any(r["squarefree"] for r in rows[:10]):
            print("  -- smallest squarefree --")
            for r in sqf_rows[:5]:
                print(
                    f"  {r['label']:11s} N={r['conductor']:7d} sqf=True  "
                    f"tam={r['tam']:3d} tors={r['tors']} ainvs={r['ainvs']}"
                )

    out_path = Path(__file__).resolve().parent / "cremona_rank2_sha_gt1.json"
    out_path.write_text(json.dumps({"total": len(all_hits), "hits": all_hits}, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
