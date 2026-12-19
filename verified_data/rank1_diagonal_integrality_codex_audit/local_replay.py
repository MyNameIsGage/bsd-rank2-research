"""Independent division-polynomial log scan, Euler factors and GP records."""
from functools import cache
from math import gcd
import json
from produce import HERE, execute
from theta import unitroot


def deep(p,a,x):
    """Test v(log(point))>=2 via psi_m. On both points psi_2=1."""
    m=p+1-a
    mod=p**(2+int(m%p==0))
    # b2=4, b4=-4, b6=1, b8=-3 for [0,1,1,-2,0]
    start=[0,1,1,3*x**4+4*x**3-12*x*x+3*x-3,
           2*x**6+4*x**5-20*x**4+10*x**3-30*x*x-8*x+11]
    @cache
    def psi(n):
        if n<5:
            return start[n]%mod
        k=n//2
        if n%2:
            return (psi(k+2)*psi(k)**3-psi(k-1)*psi(k+1)**3)%mod
        return psi(k)*(psi(k+2)*psi(k-1)**2-psi(k-2)*psi(k+1)**2)%mod
    val=psi(m)
    assert val%p==0, (p,a,x,m,val)
    return val==0


def inspect():
    rows=execute("arithmetic.gp")
    raw=json.loads(rows.pop().split(" ",1)[1])
    assert len(raw)==9589
    out={"gp":rows,"logs":{},"factors":[]}
    for x in (0,1):
        hits=[p for p,a in raw if deep(p,a,x)]
        out["logs"][x]={"all":hits,"ordinary_nonanomalous":[p for p,a in raw if a and (a-1)%p and p in hits]}
    for p,a in raw[:4]:
        mod=p**3
        u=unitroot(p,a,mod)
        inv=pow(u,-1,mod)
        roots=sorted((z for z in range(mod) if (z*z+z+1)%mod==0),key=lambda z:z%p)
        norm=(1+inv+inv*inv)%mod
        vals=[(1-z*inv)%mod for z in roots]
        assert (p-u)%p and (u-1)%p
        if roots:
            assert len(roots)==2 and (vals[0]*vals[1])%mod==norm
        else:
            assert gcd(norm,p)==1
        out["factors"].append(dict(p=p,A=u,roots=roots,numerators=vals,norm=norm,
                                    vBK=-1,vE1=int((u*u-1)%p==0)))
    assert out["factors"][1]["numerators"]==[238,300]
    print(json.dumps(out,indent=1))
    (HERE/"arithmetic.json").write_text(json.dumps(out,indent=1)+"\n")


if __name__=="__main__":
    inspect()
