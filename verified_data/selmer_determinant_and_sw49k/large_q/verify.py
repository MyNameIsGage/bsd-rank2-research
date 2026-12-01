"""Check all interval, disk, regulator, saturation and characteristic-polynomial receipts."""
import argparse
import csv
import hashlib
import json
from math import comb, isqrt
from pathlib import Path
import struct
import zlib

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]


def read(stem):
    return json.loads((HERE/(stem+".json")).read_bytes())


def output(stem):
    transcript = read(stem)
    assert transcript["returncode"] == 0 and transcript["elapsed_seconds"] <= transcript["deadline_seconds"] == 65
    assert all("Warning: increasing stack size" in line for line in transcript["stderr"])
    return transcript["stdout"]


def fields(stem):
    return {name:json.loads(value) for name,_,value in (line.partition(" ") for line in output(stem))}


def prime(n):
    return n>=2 and all(n % i for i in range(2,isqrt(n)+1))


def add(P,Q,r):
    """Affine addition on y²+y=x³+x²−2x, with None denoting infinity."""
    if P is None:
        return Q
    if Q is None:
        return P
    x,y=P
    z,t=Q
    if x==z and (y+t+1)%r==0:
        return None
    if P==Q:
        slope=(3*x*x+2*x-2)*pow(2*y+1,-1,r)%r
    else:
        slope=(t-y)*pow(z-x,-1,r)%r
    u=(slope*slope-1-x-z)%r
    return u,(slope*(x-u)-y-1)%r


def multiply(n,P,r):
    total=None
    while n:
        if n%2:
            total=add(total,P,r)
        P=add(P,P,r)
        n//=2
    return total


def encode(P):
    return [0] if P is None else list(P)


def verify_reduction(r,p,k,line,A,B):
    a=multiply(k,(0,0),r)
    b=multiply(k,(1,0),r)
    assert encode(a)==A and encode(b)==B
    assert (a is not None or b is not None) and multiply(p,a,r) is None and multiply(p,b,r) is None
    # A point of order p exists. Hasse permits exactly one multiple of p.
    bound=isqrt(4*r)
    assert (r+1-bound+p-1)//p == (r+1+bound)//p == k
    if a is None:
        assert line==[0,1]
    else:
        assert line[0]==1 and multiply(line[1],a,r)==b


def check(p, trace, census_row):
    geo=fields(f"curve-{p}")
    high=fields(f"height4-{p}")["height"]
    assert geo["model"] == [389,389,1,5,2,2,1,2]
    lo = geo["height"]
    assert lo[:2] == high[:2] == [p,trace] and lo[2]>=2 and high[2]>lo[2] and lo[3:]==high[3:]
    assert 1 < trace%p < p and lo[3]==0
    m=p*p
    hp,hq,hpq=(int(census_row[k]) for k in ("height_P","height_Q","height_PplusQ"))
    mixed=(hpq-hp-hq)*pow(2,-1,m)%m
    assert (hp*hq-mixed**2)%m==int(census_row["R_scaled"])==lo[4]
    assert int(census_row["scale_exponent"])==0 and int(census_row["modulus_exponent"])==2
    assert census_row["reduction"]=="ordinary" and int(census_row["a_q"])==trace
    reg=lo[4]%p
    eps=(1-pow(trace,-1,p))**2%p
    assert reg and eps
    anchor,ap,disc,legendre=geo["frobenius"]
    assert prime(anchor) and disc==ap*ap-4*anchor and legendre == -1 and pow(disc,(p-1)//2,p)==p-1

    reference_card=1+sum((y*y+y-x**3-x*x+2*x)%anchor==0 for x in range(anchor) for y in range(anchor))
    assert ap==anchor+1-reference_card
    sats=[json.loads(line) for line in output(f"saturation-{p}")]
    assert sats[-1][0]=="transverse" and sats[-1][2]==len(sats)-1
    all_lines=[]
    for q,r,card,k,v,A,B in sats[:-1]:
        assert q==p and prime(r) and card==k*p and k%p and v[0] in (0,1) and (v[0] or v[1]==1)
        verify_reduction(r,p,k,v,A,B)
        all_lines.append((r,v))
    r,(u,v)=all_lines[0]; t,(x,y)=all_lines[-1]
    determinant=(u*y-v*x)%p
    assert r!=t and determinant
    manin=fields(f"symbols-{p}")
    assert manin["meta"][:4]==[p,trace,389,0]
    archived=json.loads((DATA/"prime16231/manin_table.json").read_bytes())
    assert archived["common_denominator"]==1 and manin["table"]==archived["numerators"]
    assert all(j == (-(pow(a,p-1,p*p)-1)//p)%p for a,j,_,_ in manin["samples"])
    m=read(f"moments-{p}")
    assert m["sample_checks"]==len(manin["samples"])==30 and m["samples_beyond_int32"]>=1
    assert m["n"]==p*p and m["ap"]==trace and m["parents_checked_up_to_sign"]==(p-1)//2
    left=1
    for row in m["chunks"]:
        assert row["first"]==left < row["stop"] and row["stop"]-left<=512
        assert row["moments"][6:]==[2*p*(row["stop"]-left),0] and row["elapsed"]<65
        left=row["stop"]
    assert left==(p+1)//2
    sums=[sum(row["moments"][k] for row in m["chunks"]) for k in range(8)]
    assert sums==m["moments"] and sums[0]==0 and sums[3:]==[0,0,0,p*(p-1),0]
    h=read(f"cubic-{p}")
    data=zlib.decompress((HERE/h["file"]).read_bytes())
    assert hashlib.sha256(data).hexdigest()==h["uncompressed_sha256"]
    bins=struct.unpack(f"<{p}i",data)
    J=(-(pow(389,p-1,p*p)-1)//p)%p
    assert h["J"]==J and all(bins[i]==bins[(-J-i)%p] for i in range(p))
    fine=[sum(comb(j,k)*v for j,v in enumerate(bins)) for k in range(4)]
    assert fine==h["finesum_integer_0_through_3"] and fine[:2]==sums[:2]
    assert sum((comb(j,2)%p)*v for j,v in enumerate(bins))==sums[2]
    values=[v*pow(2*trace**2,-1,p)%p for v in fine]
    assert values==h["coefficients_mod_q"] and values[:3]==m["coefficients_mod_q"] and values[:2]==[0,0]
    c2=values[2]; c3=values[3]
    assert c3==(-1-J*pow(2,-1,p))*c2%p and c2
    result=read(f"result-{p}")
    assert (result["prime"],result["trace"],result["c2"])==(p,trace,c2)
    assert result["normalized_regulator_mod_q2"]==lo[4] and result["normalized_regulator_mod_q"]==reg
    assert result["ordinary_euler_factor_mod_q"]==eps and result["ratio"]==c2*pow(eps*reg,-1,p)%p
    assert result["saturation_determinant_mod_q"]==determinant
    return dict(prime=p,trace=trace,c2=c2,regulator=reg,euler=eps,leading_unit_ratio=result["ratio"],
                c3=c3,saturation_determinant=determinant,unit_disks=p*(p-1))


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--write",action="store_true")
    opts=ap.parse_args()
    enumerated=[json.loads(line.removeprefix("prime ")) for line in output("selection")]
    assert enumerated[0][0]>48889 and enumerated[-1][0]>49000
    assert [row[0] for row in enumerated]==[n for n in range(48890,enumerated[-1][0]+1) if prime(n)]
    assert all(ord==int(389%p!=0 and a%p!=0) for p,a,ord in enumerated)
    assert not any(p>49000 and ord for p,_,ord in enumerated[:-1]) and enumerated[-1][2]
    selected={p for p,_,ordinary in enumerated if ordinary}
    with (DATA/"uniformity_lemma/census/regulators.csv").open(encoding="utf8") as stream:
        census={int(r["q"]):r for r in csv.DictReader(stream) if int(r["q"]) in selected}
    assert set(census)==selected
    rows=[check(p,a,census[p]) for p,a,ordinary in enumerated if ordinary]
    summary=dict(rows=rows, n_certificates=len(rows), total_unit_disks=sum(r["unit_disks"] for r in rows),
                 exact_reflected_bins=sum(r["prime"] for r in rows),
                 direct_pari_cusp_checks=30*len(rows),
                 statement="Sha(389a1/Q)[p^infty] is trivial at each listed p.")
    if opts.write:
        (HERE/"summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
    else:
        assert summary==read("summary")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
