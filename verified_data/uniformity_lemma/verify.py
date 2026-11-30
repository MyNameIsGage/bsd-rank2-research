"""Reconcile the million-prime enumeration, split-prime statistics and reported controls offline."""
import csv
from collections import Counter
import hashlib
import json
from math import isqrt
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
REPORT = HERE.parents[1]/"synthesis"/"uniformity_lemma_deepdive.md"


def require(value, reason):
    if not value:
        raise ArithmeticError(reason)


def read_json(name):
    return json.loads((HERE/name).read_bytes())


def check_census():
    census_path = HERE/"census"/"regulators.csv"
    with census_path.open(encoding="ascii", newline="") as stream:
        rows = list(csv.DictReader(stream))
    summary, checks = read_json("census/summary.json"), read_json("census/checks.json")
    # Eratosthenes with a boolean array independent of the released row labels.
    limit = 1_000_000
    sieve = bytearray(b"\1") * (limit+1)
    for d in range(2, isqrt(limit)+1):
        if sieve[d]:
            sieve[d*d::d] = bytes((limit-d*d)//d+1)
    primes = [q for q in range(5,limit+1) if sieve[q]]
    require([int(r["q"]) for r in rows] == primes, "census prime sequence")
    require(len(primes) == checks["independent_ellan_traces"] == 78496, "PARI traces")
    digest = hashlib.sha256(census_path.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
    require(digest == summary["csv_sha256_lf"] == checks["regulator_csv_sha256_lf"], "census digest")
    anomalous = {z["q"]: z for z in read_json("census/anomalous.json")}
    valuations, classified, positive = Counter(), Counter(), []
    for q, row in zip(primes, rows, strict=True):
        a = int(row["a_q"])
        A = int(row["cartier_omega"])
        require(A == a % q, f"Cartier and Frobenius traces at {q}")
        tag = ("bad" if q == 389 else "supersingular" if not A else
               "anomalous" if (q+1-a)%q == 0 else "ordinary")
        require(row["reduction"] == tag, f"reduction at {q}")
        classified[tag] += 1
        if tag in ("supersingular","bad"):
            require(not row["valuation"], f"outside scalar domain at {q}")
            continue
        B, e = int(row["cartier_xomega"]), int(row["E2_mod_q"])
        require((A*(e-4)-12*B) % q == 0, f"Katz value at {q}")
        R = int(row["R_scaled"])
        k, scale = int(row["modulus_exponent"]), int(row["scale_exponent"])
        require(0 < R < q**k, f"unresolved determinant at {q}")
        if tag == "ordinary":
            hs = [int(row["height_"+point]) for point in ("P","Q","PplusQ")]
            require(k==2 and scale==0, f"height precision at {q}")
            require((4*(R-hs[0]*hs[1])+(hs[2]-hs[0]-hs[1])**2) % (q*q)==0,
                    f"polarized regulator at {q}")
        else:
            require(k==3 and scale==4, f"anomalous precision at {q}")
            control = anomalous[q]
            for lift in (0,1):
                x,y,total = control[f"scaled_gram_at_lift_{lift}"]
                require((4*(R-x*y)+(total-x-y)**2) % (q**3) == 0 and
                        control[f"scaled_det_at_lift_{lift}"] == R, f"two-lift regulator at {q}")
        v = -scale
        while R % q == 0:
            v += 1
            R //= q
        require(v == int(row["valuation"]), f"valuation at {q}")
        valuations[v] += 1
        if v > 0:
            positive.append((q,v,R))
    require(classified == summary["reductions"], "reduction class totals")
    require(valuations == {-2:26,0:78396,1:1} and positive == [(16231,1,1930)], "exceptions")
    require(len(anomalous) == classified["anomalous"], "anomalous coverage")
    deep, = checks["direct_frobenius_controls"]
    require(deep["q"] == 16231 and deep["valuation"] == 1 and
            deep["unit_mod_q2"] % 16231 == 1930 and deep["absolute_error_exponent"] >= 3,
            "independent positive-prime control")
    require(sum(valuations.values()) == checks["slope_independent_screens"]
            == checks["pari_projected_regulators"] == 78423, "ordinary cross-checks")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_census()
    for script, *options in [
        ("theta.py",), ("combinations/analyze.py",), ("combinations/joint.py",),
        ("combinations/joint.py","--zero-control"),
    ]:
        subprocess.run([sys.executable,"-B",str(HERE/script),*options], check=True)
    report = REPORT.read_text(encoding="utf-8")
    stats = read_json("combinations/statistics.json")
    for row in stats["scans"]:
        values = (row["q"],row["X"],row["eligible"],row["independent"],row["exact_target"],
                  row["min_abs_individual"],row["gcd_independent"])
        require("| "+" | ".join(f"{v:,}" for v in values)+" |" in report, "split-prime table")
    for scan in read_json("kurihara/mixed.json")["rows"]:
        q = scan["q"]
        for attempt in scan["attempts"]:
            delta = attempt["mixed_integer"]
            require(attempt["delta_mod_q"] == delta % q, "mixed derivative residue")
            number = f"{delta:,}".replace("-", "−")
            require(f"| {q} | {attempt['l1']} | {attempt['l2']} | {number} | {delta%q} |" in report,
                    "two-prime derivative table")
    for target in re.findall(r"\]\(([^)]+)\)", report):
        if "://" not in target:
            require((REPORT.parent/target.split("#",1)[0]).is_file(), f"local link {target}")
    print("Verified census coverage and precision, tables, split-prime controls and report links.")


if __name__ == "__main__":
    main()
