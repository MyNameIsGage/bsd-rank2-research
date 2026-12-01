"""Run a preregistered standalone GP arithmetic probe with a hard deadline."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument("tag")
parser.add_argument("gp")
parser.add_argument("--seconds", type=int, default=75)
args = parser.parse_args()
assert 0 < args.seconds < 90 and (here / (args.tag + "-plan.md")).is_file()
start = time.monotonic()
proc = subprocess.run([args.gp, "-fq", "-s", "256M", "--default", "parisizemax=2000M", str(here / (args.tag + ".gp"))],
                      timeout=args.seconds, capture_output=True, text=True)
receipt = dict(tag=args.tag, gp_stdout=proc.stdout.splitlines(), gp_stderr=proc.stderr.splitlines(),
               returncode=proc.returncode, elapsed_seconds=round(time.monotonic()-start, 3), deadline_seconds=args.seconds)
(here / (args.tag + "-result.json")).write_text(json.dumps(receipt, indent=2)+"\n", encoding="utf-8")
print(proc.stdout, proc.stderr)
if proc.returncode or "***" in proc.stderr:
    raise SystemExit(1)
