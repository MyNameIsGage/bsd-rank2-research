"""Run one registered local GP control from any directory (75-second wall limit)."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("probe", choices=["historical_curve", "algebra", "vertical"])
parser.add_argument("--gp", default=os.getenv("BSD_GP") or shutil.which("gp") or shutil.which("gp.exe"))
args = parser.parse_args()
if not args.gp:
    parser.error("supply the installed PARI/GP executable with --gp or BSD_GP")
program = (HERE / (args.probe + ".gp")).read_text(encoding="utf8")
if args.probe == "vertical":
    source = ROOT / "verified_data/frontier_calibration_and_iwasawa/rank1/ordinary.json"
    symbols = json.loads(source.read_text(encoding="utf8"))["paired_symbols"]
    vectors = [symbols[str(modulus)] for modulus in (5, 25, 125, 625)]
    if any(type(entry) is not int for vector in vectors for entry in vector):
        raise ValueError("expected integral certified paired cusp symbols")
    program = "paired = " + json.dumps(vectors) + ";\n" + program
start = time.monotonic()
proc = subprocess.run([args.gp, "-fq", "-s", "256M"], input=program, text=True,
                      capture_output=True, cwd=ROOT, timeout=75)
elapsed = time.monotonic() - start
if proc.returncode or proc.stderr.strip() or not proc.stdout.rstrip().endswith("PASS"):
    raise SystemExit(proc.stdout + proc.stderr)
output = f"PARI/GP wall time {elapsed:.3f}s (limit 75s)\n" + proc.stdout
(HERE / (args.probe + ".txt")).write_text(output, encoding="utf8")
print(output, end="")
