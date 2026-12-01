"""Recompute vertical quadratures from integral Manin edges and replay horizontal bins."""
import argparse
from csv import DictReader
import json
from math import comb, gcd
from pathlib import Path
import struct
import zlib

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]

def read(path):
    return json.loads(path.read_bytes())

def make_symbol(level, table):
    primes = [7,163] if level==1141 else [level]
    inverses = {p:[0]+[pow(t,-1,p) for t in range(1,p)] for p in primes}
    def symbol(a, n):
        earlier, old = 0,1
        total=0
        while a:
            quotient, rem=divmod(n,a)
            new=quotient*old+earlier
            i=0
            for p in reversed(primes):
                key=(new*inverses[p][old%p])%p if old%p else p
                i=(p+1)*i+key
            total+=table[i]
            earlier,old,n,a=old,new,a,rem
        return total
    return symbol

def vertical_check(level,p,geom,v):
    symbol=make_symbol(level,geom["edges"])
    den=geom["den"]*geom["invariants"][-1]
    trace,alpha,eps=v["ordinary"]
    assert trace==geom["invariants"][-2] and (alpha**2-trace*alpha+p)%p**6==0
    assert eps==(1-pow(alpha,-1,p**3))**2%p**3
    for key,(count,moments) in ((k,x) for k,x in v.items() if k.startswith("depth")):
        d=int(key[5:]); m=p**d; h=m//p
        assert count==h*(p-1)
        logs={}
        g=pow(1+p,p-1,m)
        x=1
        for j in range(h):
            logs[x]=j
            x=x*g%m
        assert len(logs)==h
        parents=[0]+[symbol(i,h) if i%p else 0 for i in range(1,h)]
        fine=pow(den*alpha**d,-1,h); coarse=pow(den*alpha**(d+1),-1,h)
        bins=[0]*h
        found=0
        for a in range(1,(m+1)//2):
            if a%p:
                j=logs[pow(a,p-1,m)]
                bins[j]+=2*(fine*symbol(a,m)-coarse*parents[a%h])
                found+=2
        assert found==count
        assert [sum(z*comb(j,k) for j,z in enumerate(bins))%h for k in range(len(moments))]==moments
    assert v["height"][0]==v["height"][1]

def horizontal_check(level,p,h,r):
    geometry=r["geometry"]
    modulus=h
    l,m=r["pair"]
    assert r["horizontal_count"]==(l-1)*(m-1) and 0<=r["seconds"]<80
    symbols=make_symbol(level,geometry["edges"])
    for a,s in geometry["cusps"]:
        assert symbols(a,l*m)==s
    (left,right)=geometry["rows"]
    for aux,card,g,x,y,b,t in [left,right]:
        assert (aux-1)%h==0 and card%h==0 and gcd(b,h)==1
        assert pow(g,(aux-1)//h*b,aux)==t
        assert pow(t,h//p,aux)!=1 and pow(t,h,aux)==1
    det=(left[3]*right[4]-left[4]*right[3])%h
    D=left[5]*right[5]*det**2%h
    assert r["determinant"]==det and r["weighted_square"]==D
    bins=r["horizontal_histogram"]
    assert len(bins)==h*h
    numerator=sum((i//h)*(i%h)*x for i,x in enumerate(bins))
    den=geometry["den"]*geometry["invariants"][-1]
    digit=numerator*pow(den,-1,h)%h
    assert (r["full_symbol_numerator"],r["full_symbol_denominator"],r["full_digit"])==(numerator,den,digit)
    assert r["kappa"]==(digit*pow(D,-1,h)%h if gcd(D,h)==1 else None)

def main():
    results=[]
    qs=[5,7,11,13,17,19,23,29,31,37,41]
    source=read(DATA/"determinant_and_sw_claude_audit/det_formula_check.json")["rows"]
    census_path=DATA/"uniformity_lemma/census/regulators.csv"
    with census_path.open(encoding="utf8") as stream:
        census={int(r["q"]):r for r in DictReader(stream) if int(r["q"]) in qs}
    for q in qs:
        r=read(HERE/f"row-389-{q}.json")
        v=r["vertical"]
        horizontal_check(389,q,q,r)
        vertical_check(389,q,r["geometry"],v)
        eq=next((x for x in source if x["q"]==q and [x["l1"],x["l2"]]==r["pair"]),None)
        if eq:
            assert r["full_symbol_numerator"]==eq["D"]
        else:
            old=read(DATA/f"selmer_determinant_and_sw49k/discovery/strict_pairs/q{q}.json")
            assert r["full_symbol_numerator"]==old["component_integer"]
        R=v["height"][0][1]
        assert R%q**2==int(census[q]["R_scaled"])
        alpha=v["ordinary"][1]; eps=v["ordinary"][2]; c2=v["depth3"][1][2]
        assert c2%q==v["depth2"][1][2]
        assert c2*pow(R*eps,-1,q*q)%(q*q)==r["cyclotomic_unit_quotient_mod_q2"]==1
        assert r["kappa"]==1 and c2%q!=1
        results.append(dict(q=q,primes=r["pair"],c2_mod_q=c2%q,c2_mod_q2=c2,R_mod_q2=R%q**2,
                      epsilon_mod_q2=eps%q**2,full_digit=r["full_digit"],weighted_square=r["weighted_square"],
                      kappa_mod_q=r["kappa"],vertical_quotient_mod_q2=1))
    q=13
    secondary=read(HERE/"row-433-13.json")
    horizontal_check(433,q,q,secondary); vertical_check(433,q,secondary["geometry"],secondary["vertical"])
    v=secondary["vertical"]
    assert v["depth2"][1][:5]==[0,0,0,0,12] and v["depth3"][1][2]==39
    R=v["height"][0][1]; eps=v["ordinary"][2]
    assert R%13==0 and (R//13)*eps%13==3
    assert secondary["kappa"]==1
    for file,p,D,digit in [("lift-25",5,11,11),("lift-25-control",5,0,0),("lift-49",7,40,40)]:
        r=read(HERE/(file+".json"))
        horizontal_check(389,p,p*p,r)
        assert r["weighted_square"]==D and r["full_digit"]==digit
    tam_control=read(HERE/"tam-control.json")
    horizontal_check(1141,5,5,tam_control)
    assert tam_control["full_symbol_numerator"]//tam_control["full_symbol_denominator"]==1955
    defects=[]
    for file in ["tam-first","tam-holdout"]:
        r=read(HERE/(file+".json")); horizontal_check(1141,5,25,r)
        assert r["kappa"]==5 and r["weighted_square"]%5
        defects.append(dict(pair=r["pair"],full_integer=r["full_symbol_numerator"]//r["full_symbol_denominator"],
                            full_digit_25=r["full_digit"],weighted_square_25=r["weighted_square"],kappa_25=5))
    tam=read(HERE/"tam-vertical.json"); v=tam["vertical"]
    vertical_check(1141,5,tam_control["geometry"],v)
    c2=v["depth6"][1][2]; R=v["height"][0][1]; epsilon=v["ordinary"][2]
    archived=read(DATA/"selmer_determinant_and_sw49k/discovery/G2.json")
    assert c2==archived["cyclotomic3125"][2]==2875 and R==archived["regulator"][0][2]==2050
    assert c2//25*pow(epsilon*(R//25),-1,125)%125==tam["normalized_quotient_mod_125"]==5
    p=16231
    irregular=read(HERE/"irregular.json")
    bins=struct.unpack("<"+"i"*p,zlib.decompress((HERE/"irregular-bins.i32le.zlib").read_bytes()))
    arch=read(DATA/"prime16231/finite_layer.json")
    assert list(bins)==arch["component_period_unstabilized_sums_by_j"] and irregular["full_unit_disks"]==p*(p-1)
    shift=(-(pow(389,p-1,p*p)-1)//p)%p
    assert all(v==bins[(-shift-j)%p] for j,v in enumerate(bins))
    coeff=[sum(x*comb(j,k) for j,x in enumerate(bins))*pow(2*128**2,-1,p)%p for k in range(9)]
    assert coeff==irregular["degree_zero_through_eight"]==arch["coefficients_mod_p"]
    assert irregular["individual_parent_hecke_checks"]==(p-1)//2 and coeff[:5]==[0,0,0,0,12954]
    assert read(DATA/"prime16231/certificate_16231.json")["weighted_sum_mod_p2"]==9534*p
    summary=dict(grid=results,irregular_389={"q":p,"c4_mod_q":12954,"lambda_an":4,"lambda_alg":4},
                 irregular_433={"q":13,"primes":secondary["pair"],"c2_mod_169":39,"c4_mod_13":12,
                                "full_mixed_integer":-191656,"weighted_square":3,"kappa":1,"lambda_an":4,"lambda_alg":4},
                 lifted_389={"kappa_mod_25":1,"kappa_mod_49":1,"deficient_mod25":0},
                 tamagawa_1141={"q":5,"transverse_mod_25":defects,"vertical_quotient_mod_125":5})
    assert secondary["full_symbol_numerator"]==summary["irregular_433"]["full_mixed_integer"]*secondary["full_symbol_denominator"]
    return summary

if __name__=="__main__":
    if not __debug__: raise SystemExit("Enable assertions when verifying these records.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="write the summary after the checks")
    args=parser.parse_args()
    result=main()
    if args.write:
        (HERE/"summary.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    else:
        assert read(HERE/"summary.json")==result
    print("Eleven two-digit vertical comparisons, all horizontal bins, two irregular lambda calculations and Tamagawa defect lifts passed.")
