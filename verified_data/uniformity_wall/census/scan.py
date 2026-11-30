"""Extend the 389a1 scalar cyclotomic regulator census through 200000."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
SW = DATA / "sw_exclusions" / "scan"
sys.path.insert(0, str(SW))
from run_scan import primes_below

FIELDS = ["p", "ap", "method", "valuation", "leading_digit", "absolute_error_exponent"]
MODEL = "[0,1,1,-2,0]"
BASIS = "[[0,0],[1,0]]"
UPPER = 200000


def run_gp(gp, commands):
    p = subprocess.run([gp, "-fq", "-s", "32000000", "--default",
                        "parisizemax=2000000000"], input=commands, text=True,
                       capture_output=True, check=False)
    if p.returncode or any("***" in line and "Warning:" not in line for line in p.stderr.splitlines()):
        raise RuntimeError(f"{p.stderr[-1000:]} {p.stdout[-150:]}")
    return p.stdout.splitlines()


def extension(gp, lo, hi):
    program = (SW / "regulators.gp").read_text(encoding="ascii")
    script = program + f"\niferr(scan({MODEL},{BASIS},389,{lo},{hi}),e,print(e);quit(1));\nquit(0)\n"
    raw = run_gp(gp, script)
    return list(csv.DictReader(io.StringIO("\n".join(raw)), fieldnames=FIELDS))


def summary(rows, source_sha, gp):
    ordinary = [r for r in rows if r["valuation"] != ""]
    anomalous = [r for r in ordinary if (int(r["ap"])-1) % int(r["p"]) == 0]
    nonanomalous = [r for r in ordinary if (int(r["ap"])-1) % int(r["p"]) != 0]
    def heuristic(sample):
        qs = [int(r["p"]) for r in sample]
        single = [1/q for q in qs]
        scale = 10**22
        scaled_lower = sum(scale//q for q in qs)
        p0 = math.exp(math.fsum(math.log1p(-x) for x in single))
        return dict(count=len(qs), sum_one_over_q=math.fsum(single),
                    reciprocal_sum_interval_numerators=[scaled_lower,scaled_lower+len(qs)],
                    interval_denominator=scale,
                    independent_variance=math.fsum(x*(1-x) for x in single),
                    independent_probability_zero=p0,
                    independent_probability_one=p0*math.fsum(1/(q-1) for q in qs),
                    observed_positive=sum(r["valuation"] != "" and int(r["valuation"])>=1 for r in sample))
    return {
        "model": [0,1,1,-2,0], "basis": [[0,0],[1,0]],
        "prime_interval_inclusive": [5, UPPER], "generator": "1+p",
        "pari_version": json.loads(run_gp(gp,"print(version());\nquit(0)\n")[0]),
        "p_lt_50000_reused_csv_sha256_lf": source_sha,
        "prime_count": len(rows), "ordinary_count": len(ordinary),
        "bad_primes": [int(r["p"]) for r in rows if r["method"]=="bad"],
        "supersingular_primes": [int(r["p"]) for r in rows if r["method"]=="supersingular"],
        "ordinary_valuation_counts": dict(sorted(Counter(int(r["valuation"]) for r in ordinary).items())),
        "anomalous_valuation_counts": dict(sorted(Counter(int(r["valuation"]) for r in anomalous).items())),
        "positive_ordinary": [r for r in ordinary if int(r["valuation"])>=1],
        "heuristics": {"all_primes": heuristic(rows), "ordinary": heuristic(ordinary),
                       "ordinary_nonanomalous": heuristic(nonanomalous),
                       "ordinary_above_previous_bound": heuristic([r for r in ordinary if int(r["p"])>50000])},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.environ.get("BSD_GP", "gp"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    source = (SW / "regulators.csv").read_bytes().replace(b"\r\n", b"\n")
    digest = hashlib.sha256(source).hexdigest()
    manifest = json.loads((SW / "checks.json").read_bytes())
    if digest != manifest["regulator_csv_sha256_lf"]:
        raise ValueError("source census integrity")
    rows = [{key: r[key] for key in FIELDS} for r in csv.DictReader(io.StringIO(source.decode("ascii")))
            if r["curve"]=="389a1" and int(r["p"])>=5]
    if [int(r["p"]) for r in rows] != primes_below(50000)[2:]:
        raise ValueError("source prime coverage")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        batches = pool.map(lambda lo: extension(args.gp, lo, min(UPPER,lo+9999)),range(50000, UPPER+1, 10000))
        for batch in batches:
            rows.extend(batch)
    if [int(r["p"]) for r in rows] != primes_below(UPPER+1)[2:]:
        raise ValueError("combined prime coverage")
    for r in rows:
        if r["method"] in ("supersingular","bad"):
            continue
        if int(r["absolute_error_exponent"])!=int(r["valuation"])+1 or not 0<int(r["leading_digit"])<int(r["p"]):
            raise ArithmeticError(f"unresolved leading digit: {r}")
    with (HERE/"regulators.csv").open("w", encoding="ascii", newline="") as dest:
        writer = csv.DictWriter(dest, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    report = summary(rows, digest, args.gp)
    (HERE/"summary.json").write_text(json.dumps(report, indent=2)+"\n", encoding="ascii")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
