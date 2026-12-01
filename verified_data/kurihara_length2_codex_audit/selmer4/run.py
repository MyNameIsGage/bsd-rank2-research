"""Localize certified triality classes and enumerate four distinct transversals."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

HERE=Path(__file__).resolve().parent
DISCOVERY=HERE.parent/"discovery"/"D1-result.json"
INPUT=HERE.parents[1]/"nontrivial_sha"/"q3"/"explicit_elements.gp"


def require(test, message):
    if not test:
        raise ValueError(message)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--gp", default=os.environ.get("BSD_GP","gp.exe"))
    args=parser.parse_args()
    reference=json.loads(DISCOVERY.read_text())
    q,level,local=json.loads(reference["gp_stdout"][0])
    require(q==3 and level==3 and len(local)==12,"D1 reference")
    primes=[row[0] for row in local]
    env=dict(os.environ,KURI_FLEX_PRIMES=str(primes))
    start=time.monotonic()
    proc=subprocess.run([args.gp,"-fq","flex.gp"],cwd=HERE,env=env,
                        capture_output=True,text=True,timeout=70)
    result=dict(deadline_seconds=70,elapsed_seconds=round(time.monotonic()-start,3),
                returncode=proc.returncode,stderr=proc.stderr,passed=False)
    (HERE/"raw.txt").write_text(proc.stdout,encoding="utf-8",newline="\n")
    try:
        require(not proc.stderr and proc.returncode==0,"GP error")
        rows={}
        quads=[]
        for line in proc.stdout.splitlines():
            tag,val=line.split(" ",1)
            val=json.loads(val)
            if tag=="row":
                p,G,z,X,plus,minus=val
                rows[p]=dict(group=G,zeta=z,X=X,u=plus[0],Y=plus[1],classes=plus[2],
                             valuations=plus[3],opposite_u=minus[0],opposite_Y=minus[1],
                             opposite_classes=minus[2],strict=[plus[2][2],(plus[2][3]+2*plus[2][0])%3])
            elif tag=="quad":
                quads.append(val)
            elif tag=="strict":
                result["anchor_rows"],result["strict_basis"],result["rank_13_31"]=val[:2],val[2:4],val[4]
            elif tag=="allrank":
                result["all_rank"]=val
            elif tag=="done":
                require(val==12,"completion marker")
        require(len(quads)==495 and set(rows)==set(primes),"full sample")
        for p,card,pcoord,qcoord in local:
            row=rows[p]
            x,y=row["classes"][:2]
            require((x or y) and (x*qcoord-y*pcoord)%3==0,"rational local slope")
            require(card==row["group"][0]*(row["group"][1] if len(row["group"])==2 else 1),
                    "local order")
        require(result["rank_13_31"]==2 and rows[13]["strict"]==[0,0]
                and rows[31]["strict"]==[0,0],"two-dimensional strict kernel")
        nonzero=sorted(v for v in quads if v[-1])
        anchor=sorted(v for v in nonzero if 13 in v[1:5] and 31 in v[1:5])
        result.update(passed=True,local_rows=rows,primes=primes,local_precisions=[24,43],
                      full_rank_quartets=len(nonzero),tested_quartets=len(quads),
                      smallest=nonzero[0] if nonzero else None,smallest_with_13_31=anchor[0] if anchor else None,
                      global_descent_sha256=hashlib.sha256(INPUT.read_bytes().replace(b"\r\n",b"\n")).hexdigest())
    finally:
        (HERE/"result.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result["all_rank"],result["full_rank_quartets"],result["smallest"],result["smallest_with_13_31"])

if __name__=="__main__":
    main()
