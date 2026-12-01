"""Inspect archived search coverage; verify every reported hit and its neighborhood in GP."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

from run import HERE, ROOT, SOURCE, PRIMES, check

GP_CODE = r"""
scan(E,q,r) = {
  my(m=2*q^2,k=(r-1)/m,primes=0,hits=List());
  for(j=k-256,k+256,my(p=1+m*j);if(!isprime(p),next);
    primes++;my(a=ellap(E,p));if((p+1-a)%q^2,next);
    my(G=ellgroup(E,p));if(#G==2 && G[2]%q==0,listput(hits,[p,a,G])));
  print("window ",[q,r,primes,Vec(hits)]);
};
E=ellinit([0,1,1,-2,0]);
S=List();forprime(p=5,3000,if(p!=389 && ellap(E,p)%p==0,listput(S,p)));
print("supersingular ",Vec(S));
"""

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--gp", default=os.environ.get("BSD_GP","gp.exe"))
    args=parser.parse_args()
    results={}
    expected={}
    calls=[]
    for q,r0 in PRIMES.items():
        data=subprocess.check_output(["git","show",f"{SOURCE}:verified_data/kurihara_length2/rsearch_q{q}.jsonl"],cwd=ROOT)
        blocks=sorted((json.loads(s) for s in data.splitlines()),key=lambda z:z["k0"])
        check(blocks[0]["k0"]==0 and all(b["q"]==q and b["k0"]<b["k1"] for b in blocks),"bounds")
        check(all(a["k1"]==b["k0"] for a,b in zip(blocks,blocks[1:])),"coverage")
        step=2*q*q
        check(all(b["rmin"]==1+step*b["k0"] and b["rmax"]==1+step*(b["k1"]-1) for b in blocks),"progression")
        hits=sorted(h for b in blocks for h in b["hits"])
        check(hits[0][0]==r0,"smallest reported hit")
        for r,a,grp in hits:
            expected[q,r]=[h for h in hits if abs(r-h[0])<=256*step]
            calls.append(f"scan(E,{q},{r});")
        results[q]=dict(blocks=len(blocks),k_stop=blocks[-1]["k1"],
                        highest_tested=blocks[-1]["rmax"], progression_primes=sum(b["primes"] for b in blocks),
                        hits=[h[0] for h in hits], smallest_reported=r0,
                        sha256=hashlib.sha256(data).hexdigest())
    start=time.monotonic()
    proc=subprocess.run([args.gp,"-fq"],cwd=HERE,input=GP_CODE+"\n".join(calls)+"\nquit\n",
                        text=True,capture_output=True,timeout=75)
    elapsed=round(time.monotonic()-start,3)
    (HERE/"Wscan-stdout.txt").write_text(proc.stdout,encoding="utf-8",newline="\n")
    check(not proc.stderr and proc.returncode==0,"GP completion")
    ss=[]
    seen=set()
    n=0
    for line in proc.stdout.splitlines():
        tag,val=line.split(" ",1)
        v=json.loads(val)
        if tag=="supersingular":
            ss=v
        else:
            q,r,primes,hits=v
            check(tag=="window" and hits==expected[q,r],"neighborhood comparison")
            n+=primes
            seen.add((q,r))
    check(ss==[107,599,1049,2957] and seen==set(expected),"control coverage")
    check(results[139]["progression_primes"]==18124638 and results[149]["progression_primes"]==15745339,"aggregate counts")
    result=dict(all_checks_passed=True,source=SOURCE,timeout_seconds=75,gp_seconds=elapsed,
                exit_code=proc.returncode,scope="archive coverage and all hit neighborhoods, no full rescan",
                neighborhood_windows=len(seen), tested_primes_in_windows=n,
                supersingular_5_to_3000=ss, search_archives=results)
    (HERE/"Wscan-result.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result))

if __name__=="__main__":
    main()
