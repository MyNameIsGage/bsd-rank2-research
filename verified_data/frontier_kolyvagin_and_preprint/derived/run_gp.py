"""Run one GP receipt with a wall-clock cap, treating PARI diagnostics as failures."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
LEGACY = HERE.parent.parent / "frontier_heegner_and_twists" / "kolyvagin"
parser = argparse.ArgumentParser()
parser.add_argument("script")
parser.add_argument("log")
parser.add_argument("--legacy", action="store_true")
parser.add_argument("--param", action="append", default=[])
parser.add_argument("--orbit", nargs=2, type=int, metavar=("ELL", "COEFFICIENT"))
args = parser.parse_args()
gp = os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
if not gp:
    parser.error("set BSD_GP to the PARI/GP executable")
cwd = LEGACY if args.legacy else HERE
source = (cwd / args.script).read_text(encoding="utf-8")
if args.orbit:
    ell, q = args.orbit
    orbits = sorted(HERE.glob(f"cm_{ell}_*.log"))
    polynomials = [p.read_text().split("polynomial=")[1].strip() for p in orbits]
    legacy_file = LEGACY / f"minpoly_D7_l{ell}_p{q}.txt"
    if len(polynomials) < 2 or len(set(polynomials)) != 1:
        parser.error("the independent precision runs disagree or are missing")
    if polynomials[0] != legacy_file.read_text().strip().splitlines()[-1]:
        parser.error("mismatch with final archived orbit")
    args.param.append(f"pol = {polynomials[0]};")
program = "\n".join(args.param + [source, "quit()"]) + "\n"
result = subprocess.run([gp, "-fq", "-s", "350000000"], input=program, cwd=cwd,
                        text=True, capture_output=True, timeout=80)
transcript = result.stdout + result.stderr
if result.returncode or "***" in transcript:
    raise RuntimeError(transcript)
(HERE / args.log).write_text(transcript, encoding="utf-8")
print(transcript)
