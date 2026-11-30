"""Find consecutive eligible primes through the twentieth nonzero Kummer determinant.

Use --curve 53295337 to scan the Sha=9 benchmark instead of 389a1.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent
CURVES = {
    "389": ([0, 1, 1, -2, 0], [[0, 0], [1, 0]], [5, 7, 11, 13]),
    "53295337": ([1, -1, 0, 94, 9], [[0, 3], [8, 31]], [5, 7]),
}


def run(gp, curve, q):
    model, points, _ = CURVES[curve]
    program = (HERE / "scan.gp").read_text(encoding="utf8")
    program += f"\niferr(scan({q},20,{model},{points}),e,print(e);quit(1));\nquit(0)\n"
    proc = subprocess.run([gp, "-fq"], input=program, text=True, capture_output=True, check=True)
    if proc.stderr.strip():
        raise RuntimeError(proc.stderr)
    rows = [json.loads(line) for line in proc.stdout.splitlines()]
    if sum(bool(row["w"]) for row in rows) != 20:
        raise ArithmeticError("Incomplete search")
    folder = HERE.parent / curve
    folder.mkdir(exist_ok=True)
    (folder / f"arithmetic-{q}.jsonl").write_text(
        "".join(json.dumps(row, separators=(",", ":")) + "\n" for row in rows), encoding="utf8"
    )
    print(f"q={q}, {len(rows)} split primes, last r={rows[-1]['r']}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--curve", choices=CURVES, default="389")
    parser.add_argument("--primes", type=int, nargs="+")
    args = parser.parse_args()
    primes = args.primes or CURVES[args.curve][2]
    if not set(primes) <= set(CURVES[args.curve][2]):
        parser.error("Unsupported coefficient prime for this curve")
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(lambda q: run(args.gp, args.curve, q), primes))
