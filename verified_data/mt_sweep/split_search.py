"""Exhaustively find 389a1's completely split primes in the progression 1 mod q².

Example: python split_search.py --gp /path/to/gp --workers 8 --output split_first.json
For a zero moment: python split_search.py --gp /path/to/gp --primes 5 --after 13001
Each search excludes r <= --after and includes every larger eligible r until --count hits.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent
PRIMES = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
          61, 67, 71, 73, 79, 83, 89, 97)


def search(gp, program, q, after, count):
    command = f"\niferr(split_search({q},{after},{count}),e,print(e);quit(1));\nquit(0)\n"
    result = subprocess.run([gp, "-fq"], input=program + command,
                            text=True, capture_output=True, check=True)
    received_q, trace, received_after, hits = json.loads(result.stdout)
    if (received_q, received_after, len(hits)) != (q, after, count):
        raise ValueError(f"Unexpected PARI/GP result at q={q}")
    rows = []
    for r, a, factors, tested, candidates, checksum in hits:
        if r <= after or (r-1) % (q*q) or factors[1] % q or factors[0]*factors[1] != r+1-a:
            raise ValueError(f"Invalid split witness at q={q}, r={r}")
        rows.append({"r": r, "trace": a, "invariant_factors": factors,
                     "progression_primes_tested": tested, "cardinality_candidates": candidates,
                     "trace_checksum": checksum})
    return {"q": q, "a_q": trace, "after_r": after, "hits": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--primes", type=int, nargs="+", default=PRIMES)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--after", type=int, default=1)
    parser.add_argument("--count", type=int, default=1)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not set(args.primes).issubset((*PRIMES, 107)) or len(set(args.primes)) != len(args.primes):
        parser.error("Select distinct primes between 5 and 100 or the supersingular control 107.")
    if min(args.workers, args.count, args.after) < 1:
        parser.error("The worker count, hit count and lower bound must be positive.")
    if args.after != 1 and len(args.primes) != 1:
        parser.error("Use one coefficient prime when resuming after a prior hit.")
    program = (HERE / "split_search.gp").read_text(encoding="utf8")
    records = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(search, args.gp, program, q, args.after, args.count)
                   for q in args.primes]
        for future in as_completed(futures):
            row = future.result()
            print(json.dumps(row), flush=True)
            records.append(row)
            if args.output:
                ordered = sorted(records, key=lambda record: record["q"])
                scratch = args.output.with_suffix(".tmp")
                scratch.write_text(json.dumps(ordered, indent=2) + "\n", encoding="utf8")
                scratch.replace(args.output)


if __name__ == "__main__":
    main()
