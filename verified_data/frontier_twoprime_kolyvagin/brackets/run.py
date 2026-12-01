"""Regenerate or verify the fixed bounded bracket census."""
import argparse
from collections import Counter
import csv
from io import StringIO
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
LIMIT = 10_000
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--gp", default=os.environ.get("BSD_GP") or shutil.which("gp"))
parser.add_argument("--check", action="store_true", help="compare to archived files")
args = parser.parse_args()
if not args.gp:
    parser.error("specify --gp or BSD_GP")

program = f"bound={LIMIT};\n" + (HERE / "sweep.gp").read_text() + "\nquit()\n"
proc = subprocess.run([args.gp, "-fq"], input=program, cwd=HERE, capture_output=True,
                      text=True, timeout=70, check=True)
if proc.stderr or "***" in proc.stdout:
    raise RuntimeError(proc.stderr + proc.stdout)
rows = list(csv.DictReader(StringIO(proc.stdout)))
by_prime = {int(row["ell"]): row for row in rows}
assert len(rows) == len(by_prime)
anchor = by_prime[19]
assert all(int(anchor[k]) for k in ("p", "q", "r_plus", "u"))
assert int(anchor["r_minus"]) == 0

def summarize(row):
    return f'b:{row["transverse_ell"]},19:{row["transverse_19"]}'

pairs = [row for row in rows if row["ell"] != "19"]
assert by_prime[349]["transverse_ell"] == "1" and by_prime[349]["u"] == "0"
assert by_prime[419]["transverse_19"] == "1"
summary = {
    "bound": LIMIT,
    "admissible_count_including_anchor": len(rows),
    "pair_count": len(pairs),
    "pair_exponent_histogram_for_second_prime": dict(sorted(Counter(
        row["residual_exponent"] for row in pairs).items())),
    "pair_support_histogram": dict(sorted(Counter(map(summarize, pairs)).items())),
    "zero_rational_rows": [int(r["ell"]) for r in pairs if r["p"] == r["q"] == "0"],
    "pair_plus_rank_histogram": dict(sorted(Counter(r["pair_rank"] for r in pairs).items())),
    "singular_support_explanation": (
        "finite-singular comparison applied to the established conductor-19 line; "
        "the 19 component also uses reciprocity against U"
    ),
    "timeout_per_subprocess_seconds": 70,
}
artifacts = {"rows.csv": proc.stdout, "summary.json": json.dumps(summary, indent=2) + "\n"}
for name, contents in artifacts.items():
    if args.check:
        if (HERE / name).read_text() != contents:
            raise ValueError(f"archived {name} differs")
    else:
        with (HERE / name).open("w", newline="\n", encoding="ascii") as file:
            file.write(contents)
print(json.dumps(summary, indent=2))
replay = subprocess.run([sys.executable, "-B", str(HERE / "replay.py")], cwd=HERE,
                        timeout=70, check=True, capture_output=True, text=True)
if args.check:
    if (HERE / "replay.txt").read_text() != replay.stdout:
        raise ValueError("independent replay transcript differs")
else:
    (HERE / "replay.txt").write_text(replay.stdout, encoding="ascii", newline="\n")
print(replay.stdout, end="")
