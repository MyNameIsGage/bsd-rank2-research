from itertools import product
from pathlib import Path
from math import gcd
import functools
import json
import os
import shutil
import subprocess
import sys
from time import monotonic

here=Path(__file__).resolve().parent
gp=os.environ.get("BSD_GP") or shutil.which("gp") or str(Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe")
def call(name,*args):
    src='read("point_search.gp");\niferr(print('+name+"("+",".join(map(str,args))+")),err,print(err);quit(1));quit(0)\n"
    x=subprocess.run([gp,"-fq","-s","260M"],cwd=here,input=src,capture_output=True,text=True,timeout=70)
    if x.returncode or x.stderr.strip():
        raise RuntimeError(x.stdout[-1300:]+x.stderr[-1000:])
    return json.loads(x.stdout)

def read(path):return json.loads(path.read_text())
def main():
    n,j=map(int,sys.argv[1:3])
    if n==2834:
        models=read(here.parent/"models196/fisher2834.json")["rows"]
        d=read(here.parent/"cyclic_fields/2834-points.json")
        known=[d["first"],d["second"]][j]
        fields=known["field"]; den=known["denominator"]
        target=[5,11][j]
    else:
        models=read(here.parent/"models196/fisher.json")["rows"]
        known=read(here.parent/"cyclic196/points.json")[j]
        fields=known["quintic"];den=known["point_den"]
        target=[2,8][j]
    owner=known["row"]
    control=call("checkParams",models[owner-1],fields,[],known["point_numerators"],den)
    checks=call("residueSieve",models[target-1],fields,n)
    nums=[list(a)+( [b]) for a in product(range(-3,4),repeat=5) for b in (1,2,3)
          if gcd(b,functools.reduce(gcd,map(abs,a)))==1]
    initial=len(nums);stages=[]
    for p,emb,ok in checks:
        allowed=set(ok);gates=[{d:{(d*v)%p for v in allowed} for d in (1,2,3)} for _ in emb]
        nums=[v for v in nums if v[-1]%p==0 or all(sum(a*b for a,b in zip(v[:5],M))%p in gate[v[-1]] for M,gate in zip(emb,gates))]
        stages.append([p,len(emb),len(ok),len(nums)])
    hits=[]
    for j0 in range(0,max(len(nums),1),12):
        count,hit=call("checkParams",models[target-1],fields,nums[j0:j0+12],[],1)
        assert count==len(nums[j0:j0+12]);hits+=hit
    out=dict(curve=n,owner=owner,cross_cover=target,field=fields,bound=3,denominators=[1,2,3],
             initial=initial,pruning=stages,survivors=nums,points=hits,owner_control=control)
    (here/f"point-search-{n}-{owner}.json").write_text(json.dumps(out,separators=(",",":"))+"\n")
    print(n,owner,target,initial,len(nums),len(hits),control)
if __name__=="__main__":main()
