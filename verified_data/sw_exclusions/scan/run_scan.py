"""Regulator census for the supplied minimal models, using PARI/GP >= 2.19.1."""
import argparse
import csv
import io
import json
import os
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
DIAGNOSTICS = {"bad", "supersingular", "ordinary_two_adic"}
HEADER = ["curve", "p", "ap", "method", "valuation", "leading_digit", "absolute_error_exponent"]


def gp_exact(value):
    if isinstance(value, list):
        return "[" + ",".join(gp_exact(entry) for entry in value) + "]"
    return str(Fraction(value))


def primes_below(bound):
    is_prime = bytearray([1]) * bound
    is_prime[:2] = bytes(2)
    for k in range(2, int((bound - 1) ** 0.5) + 1):
        if is_prime[k]:
            is_prime[k * k :: k] = bytes(len(is_prime[k * k :: k]))
    return [p for p in range(bound) if is_prime[p]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.environ.get("BSD_GP", "gp"))
    parser.add_argument("--curves", type=Path, default=HERE.parent / "curves.json")
    parser.add_argument("--output", type=Path, default=HERE / "regulators.csv")
    parser.add_argument("--bound", type=int, default=50000)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    curves = json.loads(args.curves.read_bytes())
    primes = primes_below(args.bound)
    program = (HERE / "regulators.gp").read_text(encoding="ascii")

    def run_curve(item):
        label, data = item
        model, basis, conductor = data["model"], data["basis"], data["conductor"]
        script = program + f"\niferr(scan({gp_exact(model)},{gp_exact(basis)},{int(conductor)},2,{args.bound-1}),e,print(e);quit(1));\nquit(0)\n"
        job = subprocess.run([args.gp, "-fq", "-s", "30000000", "--default",
                              "parisizemax=1200000000"], input=script,
                             text=True, capture_output=True, check=False)
        if job.returncode != 0:
            raise RuntimeError(f"{label} GP failure {job.stderr[-800:]} {job.stdout[-500:]}")
        rows = list(csv.reader(io.StringIO(job.stdout)))
        if [int(row[0]) for row in rows] != primes:
            raise ValueError(f"{label} incomplete prime enumeration: {job.stderr}")
        exceptional = []
        for row in rows:
            p, ap, method, val, digit, error = row
            if method not in DIAGNOSTICS:
                if method != "det_bound" and not method.startswith("direct_"):
                    raise ValueError(f"unrecognized method {method}")
                if not (0 < int(digit) < int(p) and int(error) == int(val) + 1):
                    raise ArithmeticError(f"uncertified {label} {row}")
                if int(val) >= 1:
                    exceptional.append((int(p), int(val)))
        print(f"{label}: {exceptional}", flush=True)
        return [[label] + row for row in rows]

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        curve_rows = list(pool.map(run_curve, curves.items()))
    with args.output.open("w", encoding="utf-8", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(HEADER)
        for rows in curve_rows:
            out.writerows(rows)


if __name__ == "__main__":
    main()
