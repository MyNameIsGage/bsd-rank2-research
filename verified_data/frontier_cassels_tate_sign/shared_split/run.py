from pathlib import Path
import os
import shutil
import subprocess
import sys

here=Path(__file__).resolve().parent
gp=os.environ.get("BSD_GP") or shutil.which("gp") or str(Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe")
src=(here/(sys.argv[1]+".gp")).read_text(encoding="utf-8")
try:
    r=subprocess.run([gp,"-fq","-s","400M"],input=src,cwd=here,capture_output=True,text=True,timeout=70)
except subprocess.TimeoutExpired as e:
    out=e.stdout or b""
    sys.stdout.write(out.decode() if isinstance(out,bytes) else out)
    print("TIMEOUT after 70 seconds; certification incomplete.")
    raise SystemExit(2)
if r.returncode or r.stderr or r.stdout.splitlines()[-1:]!=["PASS"]:
    raise SystemExit(r.stdout+r.stderr)
print(r.stdout,end="")
