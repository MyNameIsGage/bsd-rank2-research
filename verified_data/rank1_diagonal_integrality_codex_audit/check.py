"""Receipt-only consistency checks. Run with assertions enabled."""
import ast
import json
from fractions import Fraction
from math import comb
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required")
here=Path(__file__).resolve().parent
for file in here.glob("*.py"):
    ast.parse(file.read_text(encoding="utf-8"))


def data(name):
    return json.loads((here/(name+".json")).read_text())


def move(a,b,m,c=1):
    return [c*sum(comb(b,j)*a[k-j] for j in range(k+1))%m for k in range(len(a))]


V=data("vertices")
S=data("secondary")
for M,count,mass,norm in ((V["module"],33,Fraction(97,3),40),(S,36,36,28)):
    w=M["weights"][0]
    phi=M["phi"][0]
    assert len(w)==len(phi)==count
    assert sum(Fraction(1,x) for x in w)==mass
    assert sum(Fraction(v*v,x) for v,x in zip(phi,w))==norm
    assert all(d==1 and sum(row)==p+1 for p,a,d,row in M["hecke"])
T=data("theta")
C=data("comparison")
assert len(data("snapshot"))==21
assert sum(v["hecke"] for k,v in T.items() if k.startswith('139-'))==1380
assert sum(v["hecke"] for k,v in T.items() if k.startswith('2-'))==408
total=0
for p,n,v,k in [(5,2,22,14),(5,3,97,114),(7,2,15,18),(11,2,42,84),(13,2,134,86)]:
    M=p**n
    assert V[f"139-{p}"]["orbit"][0][2]==[2,-1,-1]
    raw=T[f"139-{p}"]["levels"][str(n)]
    t=C[f"q{p}_n{n}"]
    assert not raw["controls"]["0_0"]["bad"]
    assert move(raw["theta"],t["shift"],M)==t["poly"]
    assert raw["k"]==t["prediction"][-1]
    assert (raw["k"]-2*t["shift"])%M==t["k"]==k
    assert t["poly"][:3]==[0,0,v] and v%p
    total+=len(t["poly"])
assert total==41
ctrl=T["2-11"]["levels"]["2"]["controls"]
assert [len(ctrl[x]["bad"]) for x in ("0_0","0_1","84_0","84_1")]==[0,6,10,10]
assert move(ctrl["0_0"]["poly"],25,121,25)==C["calibration"]["table"]
assert move(S["coefficients"],23,121,96)==S["table"]
A=data("arithmetic")
assert A["factors"][1]["numerators"]==[238,300]
assert all(v["vBK"]==-1 for v in A["factors"])
assert "counts [[4792, 1, 1582, 3186], [10, 0, 7, 11]]" in A["gp"]
assert A["logs"]["0"]["all"]==[499] and A["logs"]["1"]["all"]==[17,227,86629]
low,high,extra=[json.loads(row.split(" ",1)[1]) for row in (here/"precision.txt").read_text().splitlines()]
assert sorted(high)==sorted([p,int(i)] for i,row in A["logs"].items() for p in row["ordinary_nonanomalous"])
assert [p for p,i,a,u,v,w in extra if u[0]==999 and v[0]==w[0]==1]==[797,2377,9049,9437]
assert len(low)==8 and len(high)==4
print("Receipts consistent. Five theta layers, 41 coefficients, both 11-entry calibrations, all four CH controls, local and precision checks.")
