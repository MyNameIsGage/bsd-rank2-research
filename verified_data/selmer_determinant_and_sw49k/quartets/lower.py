"""Recover all missing proper-divisor grids by direct evaluation of every unit."""
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import json
from math import prod
import os
from pathlib import Path
import subprocess
import sys

from compute import HERE,OLD,CACHE,compile_native,local_logs,read

if not __debug__:
    raise SystemExit("Enable assertions for this arithmetic verification.")
directory=CACHE/"lower"
directory.mkdir(parents=True,exist_ok=True)
os.environ["TEMP"]=os.environ["TMP"]=str(directory)
dll,_,cc=compile_native(directory,str(OLD/"quartets/moments.c"))
known={tuple(row["primes"]) for tag in ("train","holdout","extension")
       for row in read(OLD/"quartets"/(tag+".json"))["rows"]}
missing=[s for k in (1,2,3) for s in combinations(local_logs(),k) if s not in known]
assert len(missing)==67
def run(s):
    from time import monotonic
    start=monotonic()
    cmd=[sys.executable,"-B",str(OLD/"quartets/run.py"),"--worker",str(dll),*map(str,s)]
    command=subprocess.run(cmd,capture_output=True,text=True,timeout=80)
    if command.returncode:
        raise RuntimeError(command.stderr)
    row=json.loads(command.stdout)
    assert row["n"]==prod(s) and row["mixed_integer"]%3==0
    row["elapsed_seconds"]=round(monotonic()-start,3)
    return row
with ThreadPoolExecutor(max_workers=3) as pool:
    rows=list(pool.map(run,missing))
doc=dict(compiler=cc,source="verified_data/length4_and_sw_extension/quartets/moments.c",
         deadline_seconds=80,rows=rows)
(HERE/"lower.json").write_text(json.dumps(doc,indent=2)+"\n",encoding="utf8")
print(len(rows),"direct lower grids",sum(r["sign_pairs"] for r in rows),"sign pairs")
