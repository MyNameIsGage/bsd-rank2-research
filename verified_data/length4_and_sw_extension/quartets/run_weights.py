"""Recompute finite-field Tate weights with the same logarithm convention as the cusps."""
import json
from pathlib import Path
import subprocess
import sys
import time

here = Path(__file__).resolve().parent
started = time.monotonic()
run = subprocess.run([sys.argv[1], "-fq", str(here/"weights.gp")], capture_output=True,
                     text=True, check=True, timeout=75)
if run.stderr:
    raise RuntimeError(run.stderr)
rows = json.loads(run.stdout)
receipt = dict(columns=["prime","cardinality","primitive_root","weight","zeta","reduced_Tate_pairing"],
               rows=rows,elapsed_seconds=round(time.monotonic()-started,3),deadline_seconds=75)
(here/"weights.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8")
print([(r[0],r[3]) for r in rows])
