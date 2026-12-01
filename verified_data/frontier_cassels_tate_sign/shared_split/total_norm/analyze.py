from pathlib import Path
import json
import subprocess
from run import GP,here,read

def rank(rows):
    prog='read("rank.gp");\nv='+json.dumps(rows,separators=(",",":"))+';\niferr(print(rankCertificate(v)),e,print(e);quit(1));quit(0)\n'
    r=subprocess.run([GP,"-fq","-s","240M"],cwd=here,input=prog,text=True,capture_output=True,timeout=70)
    if r.returncode or r.stderr.strip():raise RuntimeError(r.stdout[-800:]+r.stderr[-800:])
    return json.loads(r.stdout)

def check(rows,labels):
    a,b,ix,c=rank(rows)
    out=dict(rows=len(rows),rank=a,augmented_rank=b)
    if ix!=0:
        witness=[(j-1,v) for j,v in zip(ix,c) if v]
        residue=[sum(w*rows[j][i] for j,w in witness)%5 for i in range(len(rows[0]))]
        assert residue==[0]*(len(residue)-1)+[1]
        out["dual_witness"]=[[labels[j],w] for j,w in witness]
    else:
        assert all((sum(v*w for v,w in zip(row,c))-row[-1])%5==0 for row in rows)
        out["fitting_exponents"]=[[i,v] for i,v in enumerate(c) if v]
    return out

primes=read(here/"primes.json")
raw=[];labs=[];rect=[];rlabs=[];simple=[]
for p in primes:
    rows=read(here/f"p{p}.json")
    for i,r in enumerate(rows):
        if min(r[-1])>=0:raw.append(r[-1]);labs.append([p,i])
    for d in sorted({r[1] for r in rows}):
        block={(r[0],r[3]):(j,r) for j,r in enumerate(rows) if r[1]==d}
        a,b=sorted({v for _,v in block})
        ks=sorted({k for k,_ in block})
        nonzero=[]
        for k in ks:
            if min(block[k,a][1][-1])>=0 and min(block[k,b][1][-1])>=0:nonzero.append(k)
        k0=nonzero[0]
        for k in nonzero[1:]:
            corners=[block[i,j] for i,j in ((k,a),(k,b),(k0,a),(k0,b))]
            ds=[(x-y-z+t)%5 for x,y,z,t in zip(*(R[-1] for J,R in corners))]
            rect.append(ds);rlabs.append([p,[J for J,R in corners]])
            if ds[-1] and len(simple)<3:
                ratio=corners[0][1][5]*corners[3][1][5]*pow(corners[1][1][5]*corners[2][1][5],-1,p)%p
                simple.append(dict(p=p,field_delta=d,first_indices=[k,k0],second_b=[a,b],corners=[R[5] for J,R in corners],rectangle=ratio,fifth_residue=pow(ratio,(p-1)//5,p)))
assert simple
res=dict(tested_primes=primes,candidates=len(raw[0])-1,nonexceptional_places=len(raw),pure_subfield_counterexamples=simple,raw=check(raw,labs),with_split_field_factors=check(rect,rlabs))
(here/"certificate.json").write_text(json.dumps(res,separators=(",",":"))+"\n")
print(res["raw"]["rank"],res["raw"]["augmented_rank"],res["with_split_field_factors"]["rank"],res["with_split_field_factors"]["augmented_rank"],simple[0])
