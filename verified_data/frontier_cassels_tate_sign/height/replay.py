"""Run each PARI/GP input with a separate 75-second wall-clock limit."""
from pathlib import Path
import os
import shutil
import subprocess
import sys

here = Path(__file__).resolve().parent
gp = sys.argv[1] if len(sys.argv) > 1 else os.getenv("BSD_GP") or shutil.which("gp") or shutil.which("gp.exe")
if not gp:
    raise SystemExit("Supply a PARI/GP executable or set BSD_GP.")
for name in ("literal1050", "historical1058"):
    result = subprocess.run(
        [gp, "-q", "-f", "-s", "128M", f"{name}.gp"], cwd=here, input="", capture_output=True,
        text=True, timeout=75, check=True,
    )
    if result.stderr or "PASS" not in result.stdout.splitlines():
        raise RuntimeError(result.stderr + result.stdout)
    print(result.stdout, end="")
    (here / f"{name}.txt").write_text(result.stdout, encoding="utf-8")
