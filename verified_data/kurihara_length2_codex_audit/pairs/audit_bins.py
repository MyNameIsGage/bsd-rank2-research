"""Rebuild the first pair's complete bin matrix and both exact norm marginals."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

from audit_local import HERE, REPO, archived, check


def verify(q, gp, powershell):
    start=time.monotonic()
    limit=80
    ds,_=archived("kurihara_pairs.json")
    ref=next(r["certificate"] for r in ds["runs"] if r["q"]==q)
    l,m=ref["l1"],ref["l2"]
    env=dict(os.environ,AUDIT_Q=str(q),AUDIT_L=str(l),AUDIT_M=str(m))
    raw=subprocess.run([gp,"-fq",str(HERE/"certificate.gp")],timeout=limit,
                       cwd=REPO,env=env,text=True,capture_output=True,check=True)
    check(not raw.stderr,raw.stderr)
    lines=raw.stdout.splitlines()
    check([s.split()[0] for s in lines]==["edges","checks","marginal","marginal"],"GP output")
    edges,controls,left,right=[json.loads(s.split(" ",1)[1]) for s in lines]
    check(len(edges)==390 and len(controls)==64 and len(left)==l-1 and len(right)==m-1,"table lengths")
    items=[[q,l,m,ref["g1"],ref["g2"]],edges,*controls,left,right]
    payload="".join(",".join(map(str,r))+"\n" for r in items)
    result=subprocess.run([powershell,"-NoProfile","-File",str(HERE/"bins.ps1")],
                          input=payload,text=True,capture_output=True,cwd=HERE,
                          timeout=limit-(time.monotonic()-start),check=True)
    check(not result.stderr,result.stderr)
    lines=result.stdout.splitlines(); valid=int(lines[0].split()[1])
    matrix=[list(map(int,s[4:].split(","))) for s in lines[1:] if s.startswith("bin ")]
    check(valid==(l-1)*(m-1) and matrix==ref["bins"], ("integer bin matrix",q))
    total=sum(i*j*entry for i,row in enumerate(matrix) for j,entry in enumerate(row))
    check(total==ref["D"],"integer mixed derivative")
    check(sum(map(sum,matrix))==0 and sum(i*sum(row) for i,row in enumerate(matrix))%q==0 and
          sum(j*entry for row in matrix for j,entry in enumerate(row))%q==0,"lower moments")
    return dict(q=q,l=l,m=m,elapsed_seconds=round(time.monotonic()-start,3),limit_seconds=limit,
                direct_cusp_controls=len(controls),nonzero_residue_classes_checked=[l-1,m-1],
                full_unit_count=valid,manin_table_sha256=hashlib.sha256(json.dumps(edges).encode()).hexdigest(),
                integer_mixed_moment=total,full_digit=total*pow(2,-1,q)%q,bins=matrix,
                both_norm_marginals_match=True,all_bins_match_source=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("q",type=int,choices=(17,19,23,29,31))
    ap.add_argument("--gp",default=os.environ.get("BSD_GP","gp"))
    ap.add_argument("--powershell",default="pwsh")
    args=ap.parse_args()
    result=verify(args.q,args.gp,args.powershell)
    (HERE/f"B{args.q}-result.json").write_text(json.dumps(result,separators=(",",":"))+"\n",encoding="utf-8")
    print({k:v for k,v in result.items() if k!="bins"})
