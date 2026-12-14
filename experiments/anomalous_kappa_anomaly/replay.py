"""Recompute the survey, verify the table from exact arithmetic and compare receipts."""
import argparse
import csv
import io
import json
import math
import os
from collections import Counter
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
FIELDS = ("curve N r p m tam M vR vK Runit Kunit rankP2 rankA rankAdj split c smith "
          "phi S z P2 A w adjA detA chi c6").split()
SKIPS = "curve r p m tam reason".split()
TARGETS = {"433a1": (-2, 0), "446d1": (-1, 1), "563a1": (-1, 1), "5077a1": (-2, 1)}


def insist(ok, problem):
    if not ok:
        raise ValueError(problem)


def gp(exe, program, commands=""):
    res = subprocess.run([exe, "-q", "-f", "-s", "256M", program], cwd=HERE,
                         input=commands + "\nquit\n", capture_output=True, text=True, timeout=80)
    if res.returncode or res.stderr.strip():
        raise RuntimeError(f"{program}: {res.stderr[:900]} {res.stdout[-300:]}")
    return res.stdout.splitlines()


def as_csv(fields, rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue()


def v5(n):
    if not n:
        return math.inf
    return 0 if n % 5 else 1 + v5(n // 5)


def five_check(row):
    y = int(row["c6"])
    a, b = int(row["vR"]) + 2, int(row["vK"])
    d, k = int(row["detA"]), int(row["Kunit"]) * 5**b
    rhs = 2 * (y // 5) * d
    insist(y % 5 == 0 and (y % 25 == 0) == bool(int(row["split"])), row)
    insist((k - rhs) % (25 if rhs % 5 == 0 else 5) == 0, row)
    insist(min(2, b) == min(2, v5(y) - 1 + a), row)


def compute(exe):
    primary = (HERE / "candidates.txt").read_text(encoding="ascii").splitlines()
    lines = primary + (HERE / "holdout.txt").read_text(encoding="ascii").splitlines()
    insist(len(primary) == 560 and len(lines) == 1060, "input size")
    keys = []
    for line in lines:
        # readvec evaluates GP, so first restrict the input to labels and numeric literals.
        insist(re.fullmatch(r'\["[0-9]+[a-z]+1",[0-9,\[\] /-]+\]', line), line)
        keys.append((line.split('"')[1], int(line.rsplit(",", 2)[1])))
    insist(len(set(keys)) == len(keys), "candidate keys")
    records = gp(exe, "sweep.gp")
    insist(len(records) == len(keys)+1 and records[-1] == f"DONE {len(keys)}", records[-2:])
    rows, excluded, jobs, replication, holdout = [], [], [], {}, []
    for i, record in enumerate(records[:-1], 1):
        kind, *values = record.split(",")
        insist(kind in ("SKIP", "ROW"), record)
        row = dict(zip(SKIPS if kind == "SKIP" else FIELDS, values, strict=True))
        p, r = int(row["p"]), int(row["r"])
        insist((row["curve"], p) == keys[i-1], record)
        if kind == "SKIP":
            excluded.append(row)
            continue
        if p == 5 and row["curve"] in TARGETS:
            replication[row["curve"]] = int(row["vR"]), int(row["vK"])
        if row["m"] == "10":
            five_check(row)
        if i > len(primary):
            insist((r, p, row["m"]) == (2, 5, "10"), row)
            holdout.append(row)
        S = [int(x) for x in row["S"].split()]
        mat = ";".join(",".join(map(str, S[j:j+r])) for j in range(0, r*r, r))
        jobs.append(f"checkrow(data[{i}],{int(row['M'])},[{mat}],{int(row['c'])});")
        rows.append(row)
    insist(replication == TARGETS, replication)
    split_tests = []
    for start in range(0, len(jobs), 80):
        batch = jobs[start:start+80]
        results = gp(exe, "fermat.gp", "\n".join(batch))
        insist(len(results) == len(batch), "Fermat replay incomplete")
        for row, raw in zip(rows[start:start+len(batch)], results, strict=True):
            label, p, w, A, j, b, digit = json.loads(raw)
            insist((label, p) == (row["curve"], int(row["p"])), raw)
            insist(w == list(map(int, row["w"].split())), row)
            insist(sum(A, []) == [int(x) % p for x in row["A"].split()], row)
            expected = row["split"] == "1" and row["vR"] == "-2"
            insist((j > 0) == expected, row)
            if expected:
                insist(digit == int(row["Kunit"]) * p**int(row["vK"]) % p**2, row)
                split_tests.append(dict(curve=label, p=p, j=j, b=b, Kmodp2=digit))
    insist(len(holdout) == 443 and len(rows) == 982 and len(split_tests) == 179, "sample coverage")
    return rows[:-len(holdout)], excluded, split_tests, holdout


def summarize(rows):
    counts = []
    for p, m in [(5, 10), (5, 5), (7, 7), (11, 11), (13, 13)]:
        group = [x for x in rows if (int(x["p"]), int(x["m"])) == (p, m)]
        ranks = Counter(x["r"] for x in group)
        insist(min(ranks["2"], ranks["3"]) >= 20, ranks)
        cells = Counter((int(x["vR"]) >= -1, int(x["vK"]) >= 1) for x in group)
        counts.append(dict(p=p, m=m, r2=ranks["2"], r3=ranks["3"], total=len(group),
                           Rlow_Kunit=cells[False, False], Rlow_Kdiv=cells[False, True],
                           Rhigh_Kunit=cells[True, False], Rhigh_Kdiv=cells[True, True],
                           local_torsion=sum(int(x["split"]) for x in group),
                           vR_nonnegative=sum(int(x["vR"]) >= 0 for x in group)))
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.getenv("BSD_GP", "gp"))
    parser.add_argument("--write", action="store_true", help="regenerate the CSV files")
    args = parser.parse_args()
    lifts = gp(args.gp, "order10.gp")
    insist(lifts == ["short lifts=625, split=125, adjusted=25"], lifts)
    print(lifts[0])
    rows, excluded, split_tests, holdout = compute(args.gp)
    summary = summarize(rows)
    outputs = {"sweep.csv": as_csv(FIELDS, rows),
               "holdout.csv": as_csv(FIELDS, holdout),
               "excluded.csv": as_csv(SKIPS, excluded),
               "split.csv": as_csv(["curve", "p", "j", "b", "Kmodp2"], split_tests),
               "summary.csv": as_csv(list(summary[0]), summary)}
    for filename, data in outputs.items():
        if args.write:
            (HERE / filename).write_text(data, encoding="ascii", newline="\n")
        else:
            insist((HERE / filename).read_text(encoding="ascii") == data, filename)
    print(outputs["summary.csv"], end="")
    combined = rows + holdout
    print(f"Distinct curves: {len({x['curve'] for x in combined})}")
    print("Counts by (vR >= -1, vK >= 1):",
          Counter((int(x["vR"]) >= -1, int(x["vK"]) >= 1) for x in combined))
    print("Smith exponents:", Counter(x["smith"] for x in combined))
    print("Counts by (rank of p^2 G mod p, local torsion):",
          Counter((x["rankP2"], x["split"]) for x in combined))
    for name, group in [("primary", rows), ("holdout", holdout)]:
        bad = [x["curve"] for x in group if x["m"] == "10" and
               int(x["vK"]) != int(x["vR"]) + 1 + v5(int(x["c6"]))]
        print(f"{name} exceptions to the untruncated order-ten guess: {bad}")
    print(f"Matched {len(rows)} primary + {len(holdout)} holdout pairs at two precisions "
          f"and by Fermat quotients, "
          f"{len(split_tests)} split unit-determinant checks, {len(excluded)} exclusions.")


if __name__ == "__main__":
    main()
