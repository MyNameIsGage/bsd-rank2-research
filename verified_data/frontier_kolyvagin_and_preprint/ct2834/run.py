"""Reproduce the GP calculation with an explicit 75-second process deadline."""
from pathlib import Path
import os
import subprocess
import sys

here = Path(__file__).resolve().parent
gp = sys.argv[1] if len(sys.argv) > 1 else os.environ["BSD_GP"]
command = [gp, "-q", "-f", "-s", "350M", str(here / "vertical.gp")]
run = subprocess.run(command, cwd=here, capture_output=True, timeout=75, check=True)
out = run.stdout.decode("ascii")
err = run.stderr.decode("ascii", errors="replace")
if "***" in err or "measure " not in out:
    raise RuntimeError(err + out)
(here / "vertical.txt").write_text(out.replace("\r\n", "\n"), encoding="ascii")
print(out)
