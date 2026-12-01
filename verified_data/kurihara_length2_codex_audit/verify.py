"""Replay the audit from committed receipts, without PARI or a native compiler."""
from itertools import combinations, permutations
import csv
import hashlib
import json
from math import prod
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
QS = (17,19,23,29,31)

def read(name):
    return json.loads((HERE / name).read_bytes())

def require(ok, message):
    if not ok:
        raise ValueError(message)

def pinned(name, digest):
    blob = subprocess.check_output(
        ["git","show","7084db8:verified_data/kurihara_length2/"+name], cwd=REPO)
    require(hashlib.sha256(blob).hexdigest() == digest, name)
    return json.loads(blob)

def check_pairs():
    subprocess.run([sys.executable,"-B",str(HERE/"pairs/all_integers/verify.py")],check=True)
    with (HERE/"pairs/L-pairs.csv").open(encoding="utf-8-sig") as stream:
        rows = [{key:int(value) for key,value in r.items()} for r in csv.DictReader(stream)]
    require(len({(r["q"],r["l"],r["m"]) for r in rows})==140, "140 distinct pairs")
    zeros = []
    for q in QS:
        group = [r for r in rows if r["q"]==q]
        require(len(group)==28, "each complete 8-prime graph")
        for r in group:
            det = (r["v_l"]*r["w_m"]-r["w_l"]*r["v_m"]) % q
            digit = r["b_l"]*r["b_m"]*det**2 % q
            require(det==r["det"] and digit==r["full_archived"] and
                    r["D_archived"]%q==2*digit%q, "Tate-weighted comparison")
        zeros.append(sum(r["det"]==0 for r in group))
    require(zeros==[4,2,2,1,1], "zero counts")
    return zeros

def check_witness(q):
    result = read(f"witness/W{q}-result.json")
    r = result["auxiliary_prime"]
    stem = f"witness_q{q}_r{r}"
    source = pinned(stem+".json",result["archive_sha256"])
    original = pinned(stem+".partial.json",result["partial_sha256"])
    blocks = [original["done"][str(i)] for i in range(64)]
    bins = [sum(b["bins"][j] for b in blocks) for j in range(q)]
    for exponent, _, symbol in result["fricke_fixed"]:
        bins[-exponent%q] += symbol
    bins = [2*x for x in bins]
    require(bins==source["bins"], "all superblocks and fixed cusps")
    H = sum(j*(j-1)//2*b for j,b in enumerate(bins))
    pair = result["finite_field_check"]
    (a,b),(c,d) = pair["tate_logs"]
    square = ((a*d-b*c)*pow(pair["weil_log"],-1,q))**2 % q
    require((H%q,square)==({139:(57,41),149:(126,86)}[q]) and
            H==result["integer_moments"][2] and H%q==(-2*square)%q, "witness")
    require(result["independent_farey_matches"]==result["fricke_matches"]==4*q and
            (r-1)%(2*q*q)==0 and prod(result["group"])==r+1-result["a_r"] and
            all(t%q==0 for t in result["group"]), "eligibility and sampling")
    return H%q

def det4(rows):
    return sum((-1)**sum(p[i]>p[j] for i,j in combinations(range(4),2))
               *prod(rows[i][p[i]] for i in range(4)) for p in permutations(range(4))) % 3

def check_discovery():
    for tag,D in (("D2a",-15),("D2b",-21),("D2c",0)):
        d=read(f"discovery/{tag}-result.json")
        moment=sum(i*j*x for i,row in enumerate(d["integer_bins"]) for j,x in enumerate(row))
        require(moment==d["mixed_integer"]==D and moment%3==0 and
                d["max_normalized_interval_width_upper"]<0.019, "Fourier certificate")
    for line, expected in zip(read("discovery/D3-result.json")["gp_stdout"],(1,0),strict=True):
        l,m,mat,total,full=json.loads(line)
        require(sum(i*j*x for i,row in enumerate(mat) for j,x in enumerate(row))==total
                and total*2%3==full==expected,"389a1 control")
    data=read("selmer4/result.json")
    rows={int(p):row["classes"] for p,row in data["local_rows"].items()}
    quartets=[(prod(s),s,det4([rows[p] for p in s])) for s in combinations(sorted(rows),4)]
    nonzero=[x for x in quartets if x[2]]
    require(len(quartets)==495 and len(nonzero)==281 and
            min(nonzero)==(641173,(13,31,37,43),2), "four-class localization")
    for name, value, det in (("transverse",22,21),("same-line",0,20)):
        d=read("precision/"+name+"-receipt.json")
        require(d["mixed_integer"]%25==d["D_mod25"]==value and
                d["det_mod25"]==det and d["pair_modulus_5_exponent"]==2, "finite ring")

def check_heights():
    for q in (139,149):
        line=read(f"discovery/H{q}-result.json")["gp_stdout"][0]
        _,a,count,top,lower,c2,reg,eps,ratio,prec=json.loads(line)
        u=pow(a,-1,q)
        require(count==q*(q-1) and (u**2*top-u**3*lower)*pow(2,-1,q)%q==c2
                and eps==(1-u)**2%q and c2==eps*reg%q and ratio==1, "small height bound")
    data=read("large_q/result.json")
    q=data["q"]
    d=read("large_q/moments-48869.json")
    ranges=d["chunks"]
    require(ranges[0]["first"]==1 and ranges[-1]["stop"]==(q+1)//2 and
            all(a["stop"]==b["first"] for a,b in zip(ranges,ranges[1:])), "parent coverage")
    sums=[sum(x["moments"][j] for x in ranges) for j in range(8)]
    inv=pow(data["ap"],-1,q)
    coeff=[(inv**2*sums[j]-inv**3*sums[j+3])*pow(2,-1,q)%q for j in range(3)]
    require(sums==d["moments"] and sums[6:]==[q*(q-1),0] and
            coeff==[0,0,7270] and (1-inv)**2%q==data["epsilon"] and
            data["normalized_regulator"]*data["epsilon"]%q==data["c2"]==7270,
            "large height bound")
    require(q==48869 and pow(-8,(q-1)//2,q)==q-1 and (46688-17223)%q!=0,
            "residual image and saturation certificates")

if __name__=="__main__":
    zeros=check_pairs()
    h=[check_witness(q) for q in (139,149)]
    check_discovery()
    check_heights()
    print(f"Exact and residual 140-pair checks passed; zeros {zeros}; tame digits {h}.")
    print("Three composite-cusp enclosures, 495 quartets, both mod-25 cases and three height bounds passed.")
