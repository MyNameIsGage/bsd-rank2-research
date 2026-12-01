"""Prospective check of the two fixed G1 pairs against exact full-period mixed sums."""
from array import array
from concurrent.futures import ThreadPoolExecutor
from math import gcd
import json
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic

HERE=Path(__file__).resolve().parent
DATA=HERE.parents[2]
ORIG=DATA/"equal_slope_determinant/primary"
KERNEL=DATA/"kurihara_length2_codex_audit/pairs/all_integers"
sys.path.insert(0,str(DATA/"prime16231"))
from finite_layer import compile_native
sys.path.insert(0,str(KERNEL))
from window import library

def single(q,l,m,gp):
    cache=HERE/"cache"/str(q)
    cache.mkdir(parents=True,exist_ok=True)
    os.environ["TMP"]=os.environ["TEMP"]=str(cache)
    original=(ORIG/"extended.gp").read_text(encoding="utf8").split("exportdata(p,nLow,nHigh) =",1)[0]
    script=(ORIG/"fixed_pair.gp").read_text(encoding="utf8")
    gp_code=original+script[:script.index("iferr(fixed")]
    gp_code+=r"""
run()={
 my(p=eval(getenv("PROBE_Q")),l=eval(getenv("PROBE_L")),m=eval(getenv("PROBE_T")),n=l*m);
 fixed(p,l,m);
 my(M,S);[M,S]=msfromell(ellinit([0,1,1,-2,0]),1);
 my(samples=List());
 for(i=1,18,my(a=max(1,(n-1)*i\19));while(gcd(a,n)>1,a++);
 listput(samples,[a,mseval(M,S,[oo,a/n])]));
 print("cusps ",Vec(samples))
};
iferr(run(),e,print(e);quit(1));quit(0)
"""
    env=dict(os.environ,PROBE_Q=str(q),PROBE_L=str(l),PROBE_T=str(m))
    now=monotonic()
    gp_run=subprocess.run([gp,"-fq","-s","192M"],input=gp_code,capture_output=True,text=True,timeout=70,env=env,check=True)
    assert not gp_run.stderr,gp_run.stderr
    raw=gp_run.stdout.splitlines()
    def vals(label):
        return [json.loads(line[len(label)+1:]) for line in raw if line.startswith(label+" ")]
    A,B=vals("local")
    V=vals("table")[0]
    assert len(V)==390
    table=array("b",[V[d*pow(c,-1,389)%389] if c else V[389] for d in range(389) for c in range(389)])
    (cache/"edges.bin").write_bytes(table.tobytes())
    for row in (A,B):
        p,card,g=row[:3]
        logs=bytearray(p)
        y=1
        for i in range(p-1):
            logs[y]=i%q
            y=y*g%p
            assert y!=1 or i==p-2
        (cache/f"log-{q}-{p}.bin").write_bytes(logs)
        assert (p-1)%q==card%q==0 and (p-1)%(q*q) and card%(q*q)
    dll,_,cc=compile_native(cache,str(KERNEL/"exact.c"))
    edge,lib=library(cache)
    n=l*m
    cusps=vals("cusps")[0]
    assert len(cusps)==18
    for a,v in cusps:
        assert gcd(a,n)==1 and v==lib.symbol(edge,a,n)
    def work(a):
        b=min(a+8_000_000,n//2+1)
        before=monotonic()
        args=[sys.executable,"-B",str(KERNEL/"window.py"),*map(str,(q,l,m,a,b)),str(cache)]
        run=subprocess.run(args,text=True,capture_output=True,timeout=70,check=True)
        block=json.loads(run.stdout)
        assert block["units"]==2*((b-a)-((b-1)//l-(a-1)//l)-((b-1)//m-(a-1)//m))
        return a,b,round(monotonic()-before,3),block
    with ThreadPoolExecutor(max_workers=7) as pool:
        chunks=list(pool.map(work,range(1,n//2+1,8_000_000)))
    assert chunks[0][0]==1 and chunks[-1][1]==n//2+1 and all(a[1]==b[0] for a,b in zip(chunks,chunks[1:]))
    bins=[sum(block["bins"][i] for a,b,seconds,block in chunks) for i in range(q*q)]
    total=sum(block["units"] for a,b,seconds,block in chunks)
    assert total==(l-1)*(m-1) and sum(bins)==0
    component=sum((i//q)*(i%q)*v for i,v in enumerate(bins))
    assert component%2==0
    full=component//2
    det=(A[3]*B[4]-A[4]*B[3])%q
    view=json.loads((HERE.parent/"G1.json").read_bytes())[f"q{q}"]
    assert det==view[2] and [r[3:5] for r in (A,B)]==[r[2] for r in view[1]]
    forecast=A[5]*B[5]*det**2%q
    receipt=dict(q=q,primes=[l,m],n=n,local_rows=[A,B],determinant=det,forecast_full=forecast,
                 component_integer=component,full_integer=full,full_digit=full%q,
                 weight_normalized_ratio=full*pow(forecast,-1,q)%q,total_unit_contributions=total,
                 windows=[[a,b,sec,z["units"]] for a,b,sec,z in chunks],histogram=bins,
                 gp_cusps=cusps,gp_version=vals("version")[0],canonical_manin_table=V,
                 deadline_seconds=70,total_seconds=round(monotonic()-now,3),compiler=cc)
    (HERE/f"q{q}.json").write_text(json.dumps(receipt,separators=(",",":"))+"\n",encoding="utf8")
    print({k:v for k,v in receipt.items() if k not in ("canonical_manin_table","gp_cusps","windows","histogram")},flush=True)

if __name__=="__main__":
    if not __debug__: raise SystemExit("Enable assertions.")
    for q,l,m in ((37,15541,17539),(41,11399,16319)):
        single(q,l,m,sys.argv[1])
