"""Independently verify rational normalization, incl. two supersingular cyclotomic digits."""
from fractions import Fraction as Q
import json
from math import gcd
from tame import CASES, HERE, cutoff, omega, paired, run_gp

def check(model,m,degree=0,expected=None,p=0):
    # degree is the degree of a parametrization for non-semistable cases.
    T=cutoff(m, int(run_gp(f"print(ellglobalred(ellinit({model}))[1]);")[0]))
    header,an=run_gp(f"""E=ellinit({model}); G=ellglobalred(E);
print([G[1],E.disc,ellrootno(E),elltors(E)[1],lcm(Vec(concat(Vec(ellisomat(E)[2])~))),issquarefree(G[1])]);
print(ellan(E,{T}));""")
    N,disc,w,t,iso,sf=json.loads(header)
    assert (sf or degree>0) and gcd(m,N)==1
    grid = t*(iso if sf else 6*degree)
    meta=dict(N=N,w=w,cinf=2 if disc>0 else 1,omega=omega(model,disc))
    an=[0]+json.loads(an)
    assert len(an)==T+1 and all(abs(v)<=2*k for k,v in enumerate(an))
    vals,bounds=paired(m,meta,an,grid)
    out=dict(model=model,m=m,grid=grid,**meta,**bounds)
    if p:
        assert m==p*p
        bins=[Q(0)]*p
        for a,h in enumerate(vals,1):
            if a%p:
                j=(-(pow(a,p-1,m)-1)//p)%p
                bins[j]+=h*meta["cinf"]
        assert all(x.denominator==1 for x in bins)
        out['connected_bins']=list(map(int,bins))
        assert out['connected_bins']==expected
    else:
        assert list(map(str,vals))==expected
        assert any(vals)
    return out

if __name__=="__main__":
    assert __debug__
    checks=[]
    targets={"1088j1":(23,192),"3264i2":(11,2048),"4123c1":(173,0),
             "1058d1":(11,19320),"1058c1":(11,80),"N3219":(11,0),
             "17a1":(11,0),"20a1":(29,1),"5077a1":(31,0),"11197a1":(11,0),
             "16811a1":(31,0),"18562c1":(31,0),"1141a1":(11,0),"389a1":(11,0),"37a1":(11,0)}
    for name,(m,deg) in targets.items():
        obj=json.loads((HERE/(name+'.json')).read_text())
        checks.append(check(CASES[name][0],m,deg,obj['paired'][str(m)]))
    # The large-prime row for 18745a1 uses GP. Independently anchor its
    # normalization at a small auxiliary denominator prime to 18745.
    M=CASES['18745a1'][0]
    small=run_gp(f"E=ellinit({M}); S=msfromell(E,1); print(vector(5,a,2*mseval(S[1],S[2],[oo,a/11])));",4096)
    anchor=[x.strip() for x in small[0][1:-1].split(",")]
    checks.append(dict(check(M,11,0,anchor),anchor=anchor))
    for model,p in (([1,0,1,-3,2],11),([1,-1,0,-4,4],19)):
        audit=(HERE/'audit.txt').read_text().splitlines()
        pred=next(json.loads(audit[i+1][5:]) for i,s in enumerate(audit)
                  if f", {p}, 2, " in s and s.startswith("N p ") and
                  json.loads(s.split(" => ")[1])[1]==p)
        checks.append(check(model,p*p,p=p,expected=pred))
    print(json.dumps(checks,indent=2))
