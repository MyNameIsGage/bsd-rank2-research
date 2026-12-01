"""Replay each registered coefficient in a bounded PARI/GP process."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gp", default=os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp"))
    parser.add_argument("--write", action="store_true", help="replace the versioned transcripts")
    args = parser.parse_args()
    if not args.gp:
        parser.error("set BSD_GP or pass --gp")
    jobs = [("howard_points", 5)]
    jobs.extend(("small_ordinary", q) for q in (5, 7))
    jobs.extend(("twist_units", q) for q in (11, 13))
    jobs.extend(("ordinary_references", q) for q in (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47))
    for name, q in jobs:
        source = (HERE / f"{name}.gp").read_text(encoding="utf-8")
        run = subprocess.run([args.gp, "-fq", "-s", "240000000"], cwd=HERE,
                             input=f"coefficient={q};\n" + source, timeout=75,
                             capture_output=True, text=True, check=True)
        if run.stderr or not run.stdout.strip():
            raise ValueError(run.stderr or run.stdout)
        receipt = HERE / (f"twist_unit_{q}.txt" if name == "twist_units" else f"{name}_{q}.txt")
        if args.write:
            receipt.write_text(run.stdout, encoding="utf-8")
        elif receipt.read_text(encoding="utf-8") != run.stdout:
            raise ValueError(f"receipt mismatch at {q}")
        print(run.stdout, end="")

if __name__ == "__main__":
    main()
