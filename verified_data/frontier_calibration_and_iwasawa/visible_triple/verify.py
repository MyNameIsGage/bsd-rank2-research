"""Recheck every log-bin mass sum and compare the two curves at each support."""
import argparse
import json
from itertools import product
from math import comb,prod
from pathlib import Path

HERE=Path(__file__).resolve().parent

def read(file):
    return json.loads(file.read_bytes())

def unpack(row):
    for index in product(range(5),repeat=len(row["primes"])):
        v=row["grid"]
        for i in index: v=v[i]
        yield index,v

def compare():
    full=read(HERE/"result.json");other=read(HERE.parent/"rank1/fourier.json")
    controls=read(HERE/"controls.json")
    sources=read(HERE/"sources.json")
    degree,degree2=[int(s.split()[-1]) for s in sources["alldegphi"]["rows"]]
    assert degree==full["denominator_lattice"]==172800 and degree2==3*degree
    assert len(controls["prefix"])==1000 and controls["model"]==[196794,-2**2*3**9*13*29**2,8,1,-1,[3,3]]
    assert len(full["rows"])==len(other["rows"])==7
    trace=read(HERE/"traces.json")
    assert len(trace)==150 and sum(x["count"] for x in trace)==6841648
    for i,interval in enumerate(trace):
        assert (interval["start_exclusive"],interval["stop"])==(i*800000,(i+1)*800000)
        assert interval["seconds"]<70
    out=[]
    for row,donor in zip(full["rows"],other["rows"]):
        assert row["primes"]==donor["primes"]
        n=prod(row["primes"])
        assert n==row["conductor"] and row["paired_symbols"]==prod(l-1 for l in row["primes"])//2
        assert row["max_normalized_width_upper_millionths"]<=6 and row["absolute_weight_l1_upper"]<10000
        vals=list(unpack(row));ev=list(unpack(donor))
        D=sum(prod(idx)*v for idx,v in vals)
        assert D==row["signed_full_integer"] and D%5==row["full_digit_mod5"]==row["component_digit_mod5"]
        if len(row["primes"])==1:
            assert D==controls[f"singleton{n}"]
        mismatches=[idx for (idx,v),(jdx,e) in zip(vals,ev) if v%5!=e%5]
        assert all(i==j for (i,v),(j,e) in zip(vals,ev))
        out.append(dict(primes=row["primes"],log_bins=len(vals),mismatches_mod5=len(mismatches),
                        signed_F=D,F_digit=D%5,E_digit=donor["full_digit_mod5"]))
    local=[controls[f"local{l}"] for l in [11,31,131]]
    (a,b,c),(d,e,f),(g,h,i)=[row[2] for row in local]
    det=(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))%5
    D=prod(r[3] for r in local)*det**2%5
    assert det==controls["det"]==full["localization_determinant"]==1
    assert D==controls["D"]==full["weighted_determinant"]==1
    assert all(x["F_digit"]==0 for x in out[:-1])
    assert out[-1]["signed_F"]==12067 and out[-1]["F_digit"]==out[-1]["E_digit"]==(-8*D)%5==2
    return dict(denominator=44671,rows=out,ratio_F_over_E=1,kappa_F=2)

if __name__=="__main__":
    if not __debug__: raise SystemExit("Enable assertions.")
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--write",action="store_true")
    args=p.parse_args()
    out=compare()
    if args.write:
        (HERE/"comparison.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")
    else: assert out==read(HERE/"comparison.json")
    print([(r["primes"],r["F_digit"],r["mismatches_mod5"],r["log_bins"]) for r in out["rows"]])
