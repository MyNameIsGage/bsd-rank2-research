"""Collect the partner's prime coefficients via the bounded trace routine."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"rank1"))
import traces

def main(gp,workers):
    traces.CACHE=HERE/"cache"
    traces.MODEL="[1,-1,0,234,256]"
    traces.CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows=list(pool.map(lambda s:traces.block(s,gp),range(0,traces.LIMIT,traces.STEP)))
    assert all(r["seconds"]<70 for r in rows)
    (HERE/"traces.json").write_text(json.dumps(rows,indent=2)+"\n",encoding="utf8")
    print(f"Verified {len(rows)} intervals, {sum(r['count'] for r in rows)} primes.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("gp");p.add_argument("--workers",type=int,default=14)
    a=p.parse_args();main(a.gp,a.workers)
