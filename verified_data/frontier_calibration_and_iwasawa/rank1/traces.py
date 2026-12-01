"""Build exact prime traces in independent bounded PARI intervals."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import time

import numpy as np

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cache"
MODEL = "[1,-1,0,-672055191,-6705708066275]"
STEP = 800000
LIMIT = 120000000


def block(start, gp):
    stop = min(LIMIT, start + STEP)
    out = CACHE / f"ap-{start}.bin"
    timing = out.with_suffix(".json")
    if out.exists() and timing.exists():
        return json.loads(timing.read_bytes())
    code = (f"E=ellinit({MODEL});v=List();forprime(p={start+1},{stop},"
            "listput(v,ellap(E,p)));print(Vec(v));quit\n")
    begun = time.monotonic()
    run = subprocess.run([gp, "-fq"], input=code, capture_output=True,
                         text=True, check=True, timeout=70)
    if run.stderr:
        raise RuntimeError(run.stderr)
    data = np.array(json.loads(run.stdout), dtype="<i2")
    out.write_bytes(data.tobytes())
    row = dict(start_exclusive=start, stop=stop, count=len(data),
               sha256=hashlib.sha256(data.tobytes()).hexdigest(),
               seconds=round(time.monotonic()-begun, 3))
    timing.write_text(json.dumps(row)+"\n", encoding="utf8")
    return row


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("gp")
    p.add_argument("--workers", type=int, default=12)
    args = p.parse_args()
    CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(lambda s: block(s, args.gp), range(0,LIMIT,STEP)))
    (HERE/"trace-runs.json").write_text(json.dumps(rows,indent=2)+"\n",encoding="utf8")
    print(f"Computed {sum(r['count'] for r in rows)} prime traces")
