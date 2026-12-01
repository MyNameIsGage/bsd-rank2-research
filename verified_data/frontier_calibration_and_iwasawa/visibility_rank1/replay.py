import os
import pathlib
import shutil
import subprocess
import sys

root = pathlib.Path(__file__).resolve().parent
binary = (sys.argv[1] if len(sys.argv) > 1 else
          os.environ.get("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp"))
if not binary:
    binary = pathlib.Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
proc = subprocess.run([str(binary), "-fq"], input=(root / "local.gp").read_bytes(),
                      capture_output=True, timeout=75, check=True)
if proc.stderr:
    raise RuntimeError(proc.stderr.decode(errors="replace"))
print(proc.stdout.decode().replace("\r", "").rstrip())
