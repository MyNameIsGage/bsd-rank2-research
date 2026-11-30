"""Run exact GP search on disjoint progression intervals, with JSON-line receipts.

Example: python split_blocks.py --q 73 --first-k 1 --width 250000 --blocks 10
The interval [first_k,last_k] means r=1+2*q*q*k, endpoints included. A hit
stops that piece at the first eligible r. Other pieces remain independent.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess

from split_search import HERE


def evaluate(program, gp, q, low, high):
    command = f"\niferr(split_block({q},{low},{high}),e,print(e);quit(1));\nquit(0)\n"
    run = subprocess.run([gp, "-fq"], input=program+command, text=True,
                         capture_output=True, check=True)
    received_q, first, last, primes, candidates, checksum, hits = json.loads(run.stdout)
    if (received_q, first, last) != (q, low, high):
        raise ValueError("GP returned a different block")
    return {"q": q, "first_k": low, "last_k": high, "tested": primes,
            "cardinality_candidates": candidates, "trace_checksum": checksum, "hits": hits}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--q", required=True, type=int)
    parser.add_argument("--first-k", type=int, default=1)
    parser.add_argument("--width", type=int, default=250000)
    parser.add_argument("--blocks", type=int, default=1)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if min(args.first_k, args.width, args.blocks, args.workers) < 1:
        parser.error("Block counts and bounds must be positive.")
    program = (HERE/"split_search.gp").read_text(encoding="utf8")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = []
        for i in range(args.blocks):
            low = args.first_k + i*args.width
            futures.append(pool.submit(evaluate, program, args.gp, args.q, low, low+args.width-1))
        for future in as_completed(futures):
            row = json.dumps(future.result())
            print(row, flush=True)
            if args.output:
                with args.output.open("a", encoding="utf8") as output:
                    output.write(row+"\n")


if __name__ == "__main__":
    main()
