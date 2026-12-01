from pathlib import Path
import os
import subprocess
import sys

here = Path(__file__).resolve().parent
gp = os.environ.get("BSD_GP") or Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
if len(sys.argv) != 3 or sys.argv[2] not in {"2834", "196794"}:
    raise SystemExit("Usage: python -B run.py SCRIPT_STEM 2834|196794")
stem, target = sys.argv[1:]
script = (here / (stem + ".gp")).read_text(encoding="utf-8")
models = {"2834": [[1,-1,1,-8109,-279017], [1,0,0,-607,5721], [-28,45]], "196794": [[1,-1,0,-672055191,-6705708066275], [1,-1,0,234,256], [-1,5]]}
a,b,p = models[target]
preamble = f"E=ellinit({a}); F=ellinit({b}); P2={p}; target={target};\n"
proc = subprocess.run([str(gp), "-fq", "-s", "256M"], cwd=here, input=preamble+script+"\n", text=True, capture_output=True, timeout=75)
if proc.returncode or proc.stderr or "PASS" not in proc.stdout.splitlines()[-1:]:
    raise SystemExit(proc.stdout + proc.stderr)
print(proc.stdout, end="")
