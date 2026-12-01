from pathlib import Path
import os
import shutil
import subprocess
import sys

here = Path(__file__).resolve().parent
gp = os.environ.get("BSD_GP") or shutil.which("gp") or Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
name = sys.argv[1]
script = (here / (name + ".gp")).read_text(encoding="utf-8")
test = subprocess.run([str(gp), "-fq", "-s", "500M"], cwd=here, input=script, text=True, capture_output=True, timeout=75)
if test.returncode or test.stderr or test.stdout.splitlines()[-1:] != ["PASS"]:
    raise SystemExit(test.stdout + test.stderr)
print(test.stdout, end="")
