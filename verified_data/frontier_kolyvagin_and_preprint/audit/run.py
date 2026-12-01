"""Replay either independent PARI check from the checkout. Set BSD_GP to gp.exe."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("task", choices=["heegner5", "tamagawa"])
ap.add_argument("--gp", default=os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp"))
args = ap.parse_args()
if not args.gp:
    ap.error("supply --gp or BSD_GP")
with (HERE / (args.task + ".gp")).open("rb") as source:
    process = subprocess.run([args.gp, "-fq", "-s", "192M"], stdin=source, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, cwd=HERE, timeout=80)
log = process.stdout.decode("utf-8", errors="replace").replace("\r\n", "\n")
print(log, end="")
if process.returncode or "***" in log or not log.rstrip().endswith("PASS"):
    raise SystemExit("GP verification failed")
(HERE / (args.task + ".txt")).write_text(log, encoding="utf-8", newline="\n")
