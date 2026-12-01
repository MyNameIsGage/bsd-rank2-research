"""Run a preregistered probe with a wall clock limit and persist its outcome."""
import datetime
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

here = Path(__file__).resolve().parent
tag = sys.argv[1]
if not (here / (tag + "-plan.md")).is_file():
    raise ValueError("missing preregistration")
if (here / (tag + "-result.json")).exists():
    raise ValueError("checkpoint exists, choose a new probe tag")
ts = datetime.datetime.now(datetime.timezone.utc)
if tag in ("S1", "S4"):
    gp = shutil.which("gp") or str(Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe")
    args = [gp, "-fq", str(here / ("slopes.gp" if tag == "S1" else "edgecases.gp"))]
else:
    args = [sys.executable, "-B", str(here / "mixed.py"), *sys.argv[2:]]
started = time.monotonic()
with (here / (tag + "-stdout.txt")).open("wb") as out:
    try:
        rc = subprocess.run(args, cwd=here, stdout=out, stderr=subprocess.STDOUT, timeout=75).returncode
        outcome = "completed" if rc == 0 else "failed"
    except subprocess.TimeoutExpired:
        outcome, rc = "timeout", None
result = dict(started_utc=ts.isoformat(), wall_seconds=round(time.monotonic()-started,3),
              timeout_seconds=75, exit_code=rc, outcome=outcome, arguments=[Path(args[0]).name,*[Path(a).name for a in args[1:]]])
if tag == "S1" and rc == 0:
    rows = []
    for line in (here / (tag+"-stdout.txt")).read_text().splitlines():
        q,l,a,n,g,x,y,t = map(int,line.split())
        rows.append(dict(q=q,l=l,a=a,n=n,g=g,x=x,y=y,tau=t))
    result["rows"] = rows
    result["lines"] = {q:sorted({(r["x"],r["y"]) for r in rows if r["q"] == q and (r["x"] or r["y"])}) for q in (13,17)}
(here / (tag+"-result.json")).write_text(json.dumps(result,indent=2)+"\n",encoding="ascii")
print(json.dumps({k:v for k,v in result.items() if k!="rows"}))
sys.exit(0 if outcome == "completed" else 1)
