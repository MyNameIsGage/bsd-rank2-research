"""Reproduce the independent three-digit Mazur–Rubin control."""
from pathlib import Path
import os
import subprocess
import sys

here = Path(__file__).resolve().parent
gp = sys.argv[1] if len(sys.argv) > 1 else os.environ["BSD_GP"]
result = subprocess.run([gp, "-q", "-f", str(here / "mr1058.gp")],
                        capture_output=True, text=True, timeout=70, check=True)
if result.stderr or "determinants" not in result.stdout:
    raise RuntimeError(result.stderr + result.stdout)
(here / "mr1058.txt").write_text(result.stdout, encoding="ascii")
print(result.stdout)
