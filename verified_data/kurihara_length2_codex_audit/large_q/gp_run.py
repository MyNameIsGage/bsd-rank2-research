"""Run one bounded PARI job and save its verbatim output and elapsed wall time."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
GP_DEFAULT="C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"


def gp_run(source, label, q=None, gp=None):
    cmd=[gp or os.getenv("BSD_GP",GP_DEFAULT),"-fq","-s","512M","--default","parisizemax=1800M",str(source)]
    start=time.monotonic()
    out={"deadline_seconds":65,"source":source.relative_to(ROOT).as_posix(),"q":q}
    try:
        p=subprocess.run(cmd,text=True,capture_output=True,cwd=ROOT,timeout=65,
                         env={**os.environ,"AUDIT_PRIME":str(q or 0)})
        out.update(returncode=p.returncode,stdout=p.stdout.splitlines(),stderr=p.stderr.splitlines())
    except subprocess.TimeoutExpired:
        out.update(returncode=None,stdout=[],stderr=["65-second timeout"])
    out["elapsed_seconds"]=round(time.monotonic()-start,3)
    (HERE/(label+".json")).write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
    if out["returncode"]!=0 or any("***" in line and "Warning: increasing stack size" not in line for line in out["stderr"]):
        raise ValueError(out)
    return out


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("source")
    ap.add_argument("label")
    ap.add_argument("--q",type=int)
    args=ap.parse_args()
    print(gp_run(HERE/args.source,args.label,args.q))

