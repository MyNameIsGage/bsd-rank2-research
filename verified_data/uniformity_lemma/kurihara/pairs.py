"""Independent, exact two-log Kurihara controls for 389a1."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from math import gcd
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
sys.path.insert(0, str(DATA/"mt_sweep"))
from gpu_moment import table


def gp(exe, program):
    code=(HERE/"direct.gp").read_text(encoding="utf-8-sig")+"\n"+program+"\nquit(0)\n"
    res=subprocess.run([exe,"-fq","-s","128M"],input=code,text=True,capture_output=True)
    if res.returncode or "***" in res.stderr:
        raise RuntimeError(res.stdout[-250:]+res.stderr[-400:])
    return [json.loads(z) for z in res.stdout.splitlines()]


def least_root_logs(l,q):
    for g in range(2,l):
        logs = [-1]*l
        b=1
        for j in range(l-1):
            if logs[b]>=0:
                break
            logs[b]=j%q
            b=b*g%l
        else:
            return g,logs
    raise ValueError("no primitive root")


def forward_bins(n,q,logs1,logs2,edges):
    l,t=len(logs1),len(logs2)
    bins=[0]*(q*q)
    count=0
    # Independent path recurrence using convergent denominators from infinity.
    for a in range(1,n):
        j,k=logs1[a%l],logs2[a%t]
        if min(j,k)<0:
            continue
        last,cur,value=0,1,0
        x,y=n,a
        while y:
            quotient,rem=divmod(x,y)
            den=last+cur*quotient
            value+=edges[den%389*389+cur%389]
            last,cur=cur,den
            x,y=y,rem
        bins[j*q+k]+=value
        count+=1
    if count != (l-1)*(t-1):
        raise ValueError("unit coverage")
    return bins


def run(exe,q,edges):
    E="E=ellinit([0,1,1,-2,0]);"
    candidates=gp(exe,E+f"aux(E,{q},10000);")
    if len(candidates)<2:
        raise ValueError("auxiliary range")
    records=[]
    for i,(l2,a2,group2) in enumerate(candidates):
        for l1,a1,group1 in candidates[:i]:
            n=l1*l2
            g1,logs1=least_root_logs(l1,q)
            g2,logs2=least_root_logs(l2,q)
            bins=forward_bins(n,q,logs1,logs2,edges)
            [pari]=gp(exe,E+f"[M,S]=msfromell(E,1);mixed(M,S,{q},{l1},{l2},{g1},{g2});")
            if bins!=pari:
                raise ValueError(f"bin mismatch at {q}:{n}: {bins[:10]} vs {pari[:10]}")
            mixed=sum((i//q)*(i%q)*v for i,v in enumerate(bins))
            m1=sum((i//q)*v for i,v in enumerate(bins))
            m2=sum((i%q)*v for i,v in enumerate(bins))
            if any(val%q for val in (sum(bins),m1,m2)):
                raise ValueError("unexpected lower terms")
            ideal = gcd(l1-1,l1+1-a1,l2-1,l2+1-a2)
            fixed = [sum(x%q==0 for x in G) for G in (group1,group2)]
            if ideal%q or ideal%(q*q)==0 or (mixed%q and fixed != [1,1]):
                raise ValueError("local ideal or primitive-witness ranks")
            records.append(dict(l1=l1,l2=l2,n=n,g1=g1,g2=g2,units=(l1-1)*(l2-1),
                                ideal_gcd_over_Z=ideal,local_fixed_dimensions=fixed,
                                bins=[bins[j*q:(j+1)*q] for j in range(q)],
                                mass=sum(bins),linear_1=m1,linear_2=m2,
                                mixed_integer=mixed,delta_mod_q=mixed%q))
            if mixed%q:
                return dict(q=q,primes_through_last_factor=candidates[:i+1],attempts=records)
    raise ValueError(f"no witness up to {candidates[-1][0]} at {q}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default=os.environ.get("BSD_GP","gp"))
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    edges=memoryview(table()).cast("b")
    with ThreadPoolExecutor(max_workers=4) as pool:
        results=list(pool.map(lambda q:run(args.gp,q,edges),(5,7,11,13)))
    [version]=gp(args.gp,"print(version());")
    raw=(DATA/"prime16231"/"manin_table.json").read_bytes().replace(b"\r\n",b"\n")
    if gcd(*json.loads(raw)["numerators"])!=1:
        raise ValueError("plus-symbol integral content")
    report=dict(model=[0,1,1,-2,0],period="real identity component",
                path="infinity to a/n, both signs",exponents="least nonnegative log_g(a) modulo q",
                software=dict(python=sys.version.split()[0],pari=version),
                manin_table_sha256_lf=sha256(raw).hexdigest(),rows=results)
    out=HERE/"mixed.json"
    if args.write:
        out.write_text(json.dumps(report,indent=2)+"\n",encoding="ascii")
    elif json.loads(out.read_bytes())!=report:
        raise ValueError("release receipt mismatch")
    for row in results:
        print(row["q"],[(a["l1"],a["l2"],a["mixed_integer"],a["delta_mod_q"]) for a in row["attempts"]])


if __name__=="__main__":
    main()
