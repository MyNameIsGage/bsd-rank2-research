"""Check residual pair digits against independently enumerated finite-field data."""
import argparse
import csv
import hashlib
import itertools
import json
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
REV = "7084db8"
SOURCE = "verified_data/kurihara_length2"


def archived(name):
    blob = subprocess.check_output(["git", "show", f"{REV}:{SOURCE}/{name}"], cwd=REPO)
    return json.loads(blob), hashlib.sha256(blob).hexdigest()


def check(condition, message):
    if not condition:
        raise ValueError(str(message))


def compute(gp):
    started = time.monotonic()
    proc = subprocess.run([gp, "-fq", str(HERE/"local.gp")], cwd=REPO, capture_output=True,
                          text=True, timeout=70)
    elapsed = time.monotonic()-started
    (HERE/"L-gp.txt").write_text(proc.stdout + proc.stderr, encoding="utf-8")
    check(proc.returncode==0 and not proc.stderr, proc.stderr)
    loc = {}
    for line in proc.stdout.splitlines():
        if line.startswith("L "):
            q,l,a,cyc,g,H,T,x,y,b,t = json.loads(line[2:])
            check((q,l) not in loc, (q,l))
            loc[q,l] = dict(a=a,cyc=cyc,g=g,x=x,y=y,b=b,t=t)
    check(len(loc)==40, "40 local rows")
    return loc,elapsed


def slope(q, u):
    x,y=u["x"],u["y"]
    if x:
        return [1,(y*pow(x,-1,q))%q]
    return [0,int(y!=0)]


def verify(gp):
    loc,elapsed = compute(gp)
    ds,sha = archived("kurihara_pairs.json")
    analysis,asha = archived("analysis.json")
    dirs,dsha = archived("direct_check.json")
    per_q, pair_rows = [], []
    for run,an,direct in zip(ds["runs"],analysis["per_q"],dirs,strict=True):
        q=run["q"]
        check(q==an["q"]==direct["q"],q)
        primes=[l for qq,l in loc if q==qq]
        check(primes==[d["l"] for d in run["admissible"][:8]], ("scan",q))
        for d in run["admissible"][:8]:
            u=loc[q,d["l"]]
            check((d["a"],d["group"],d["g"],d["gp_znprimroot"],d["fixed_dim"])==
                  (u["a"],u["cyc"],u["g"],u["g"],1), ("prime metadata",q,d["l"]))
        ref=run["certificate"]
        check(len(run["scan"])==1 and all(ref[k]==v for k,v in run["scan"][0].items() if k!="seconds"), "first pair")
        baseline={ (r["l1"],r["l2"]):r for r in an["rows"] }
        records=run["scan"]+run["extra"]
        check(len(records)==len(baseline)==28 and {(r["l1"],r["l2"]) for r in records}==
              set(itertools.combinations(primes,2)), "all pairs")
        dets={}; slopes={}; ratio={}; zero=[]
        for rec in records:
            l,m=rec["l1"],rec["l2"]; a,c=loc[q,l],loc[q,m]
            p,s=slope(q,a),slope(q,c)
            old=baseline[l,m]
            check((p,s)==(old["lam1"],old["lam2"]), ("slope",q,l,m))
            check(p!=[0,0] and s!=[0,0], "projective slopes defined")
            d=(a["x"]*c["y"]-a["y"]*c["x"])%q
            dn=(p[0]*s[1]-p[1]*s[0])%q
            full=a["b"]*c["b"]*d*d%q
            comp=2*full%q; D=rec["D"]
            check((q, l*m, a["g"], c["g"],[1,1])==
                  (rec["q"],rec["n"],rec["g1"],rec["g2"],rec["fixed_dims"]),"conductor")
            check(comp==D%q==rec["D_mod_q"]==old["D_mod_q"] and
                  full==rec["kim_full_period_mod_q"], ("weighted prediction",q,l,m))
            check(rec["sum_bins"]==0 and [rec["m_const"],rec["m_lin1"],rec["m_lin2"]]==
                  old["lin"]==[0,0,0], ("archived lower moments",q,l,m))
            check(dn==old["det"] and bool(old["agree"]) and ((d==0)==(comp==0)), "vanishing")
            dets[l,m]=dn
            if dn:
                ratio[l,m]=comp*pow(dn,-1,q)%q
            else:
                zero.append([l,m,p])
            check(ratio.get((l,m))==old["ratio"], "published ratio")
            pair_rows.append(dict(q=q,l=l,m=m,v_l=a["x"],w_l=a["y"],v_m=c["x"],
                                  w_m=c["y"],b_l=a["b"],b_m=c["b"],det=d,
                                  D_archived=D,component_predicted=comp,
                                  full_predicted=full,full_archived=rec["kim_full_period_mod_q"]))
        pass_count=decidable=0
        for i,k,j,l in itertools.combinations(primes,4):
            crossed=[(i,j),(k,l),(i,l),(k,j)]
            if all(key in ratio for key in crossed):
                t=(ratio[i,j]*ratio[k,l]-ratio[i,l]*ratio[k,j])%q
                # After unit cancellation the Pluecker relation gives det(i,k)*det(j,l).
                check((t==0)==(dets[i,k]*dets[j,l]%q==0), "Pluecker test")
                pass_count+=t==0
                decidable+=1
        oldcheck=an["rank_one_ratio_test"]
        check((decidable,decidable-pass_count)==(oldcheck["quadruples"],oldcheck["failures"]),
              "rank-one quadruple counts")
        bins=ref["bins"]
        check(len(bins)==q and all(len(r)==q for r in bins),"matrix shape")
        total=sum(i*j*v for i,r in enumerate(bins) for j,v in enumerate(r))
        check(sum(map(sum,bins))==0 and total==ref["D"]==direct["D"], "certificate sum")
        check(direct["bins_identical_to_numba"] and direct["D_identical"] and
              direct["gp_generators"]==[ref["g1"],ref["g2"]], "archived direct check")
        check(len(zero)==an["zero_D"]==an["zero_det"] and an["agree"]==28,"group count")
        per_q.append(dict(q=q,pairs=28,all_weighted_digits_match=True,zero_rows=zero,
                          nonzero=28-len(zero),first_pair=[primes[0],primes[1]],
                          first_full=ref["kim_full_period_mod_q"],first_integer=total,
                          defined_quadruples=decidable,rank_one_passes=pass_count,
                          all_passes_explained_by_repeated_local_lines=True))
    anchors=[(r["q"],r["l1"],r["l2"],r["D"]) for r in ds["anchors"]]
    check(anchors==[(5,41,61,-6),(7,113,281,-2730),(7,113,673,1668),
                    (11,397,991,37852),(13,131,911,3256)], "archive anchors")
    with (HERE/"L-pairs.csv").open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(pair_rows[0]));writer.writeheader();writer.writerows(pair_rows)
    result=dict(source_revision=REV,source_sha256={"kurihara_pairs.json":sha,"analysis.json":asha,
                "direct_check.json":dsha},local_GP_seconds=round(elapsed,3),GP_limit_seconds=70,
                distinct_eligible_prime_rows=len(loc),pairs=len(pair_rows),per_q=per_q)
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--gp",default=os.environ.get("BSD_GP","gp"))
    verify(ap.parse_args().gp)
