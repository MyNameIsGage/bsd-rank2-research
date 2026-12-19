"""Turn the independent GP vertices into measures. No fitted scale in the raw data."""
import json
from math import comb
from produce import HERE, CASES

TABLE = [0,0,10,69,1,103,106,66,11,55,110]


def unitroot(p,a,m):
    A = a
    for _ in range(10):
        A = (a-p*pow(A,-1,m)) % m
    assert (A*A-a*A+p) % m == 0
    return A


def polynomial(z,p,m):
    return [sum(comb(i,k)*v for i,v in enumerate(z)) % m for k in range(p)]


def shifted(z,b,sign=1):
    return [z[(sign*(i-b))%len(z)] for i in range(len(z))]


def compare(z,target,p,m):
    """List ALL unit multipliers, inversions and translations for a target 2-jet with unit T^2."""
    ans=[]
    a=polynomial(z,p,m)
    assert a[:2]==target[:2]==[0,0]
    scale=target[2]*pow(a[2],-1,m)%m
    for e in (1,-1):
        # cubic term determines shift uniquely
        y=polynomial(shifted(z,0,e),p,m)
        b=(target[3]-scale*y[3])*pow(target[2],-1,m)%m
        if polynomial([scale*v for v in shifted(z,b,e)],p,m)==target:
            ans.append([scale,b,e])
    return ans


def reflections(z,m=None):
    return [k for k in range(len(z)) if all(
        ((v-z[(-i-k)%len(z)])%m if m else v-z[(-i-k)%len(z)])==0
        for i,v in enumerate(z))]


def analyze(data,d,p,N):
    case=data[f"{d}-{p}"]
    _,_,gross=case["orbit"][0]
    h=len(gross)
    assert gross==([2,-1,-1] if d==139 else [0])
    _,_,s,rho,_=case["root"][0]
    a=p-sum(y*(y+1)%p==(x**3+x*x-2*x)%p for x in range(p) for y in range(p))
    m=p**(N-1)
    A=unitroot(p,a,m)
    u=p+1
    full=p*m
    # Kill the Teichmuller component by taking the (p-1)-st power.
    logs={pow(u,i*(p-1),full):i for i in range(m)}
    def ind(x):
        return logs[pow(x,p-1,full)]
    ell=ind(rho)*pow(h,-1,m)%m
    V={}
    sums={}
    tests=0
    for j,k,W in case["values"]:
        q=p**k
        b=q//p
        c=j-1
        V[c,k]=dict(zip((i for i in range(q) if i%p), W,strict=True))
        Z=sums.setdefault(k,[0]*b)
        for i,v in V[c,k].items():
            Z[(ind(i)-c*ell)%b]+=v
        if k==1:
            assert sum(W)==a*gross[c]-gross[c-1]-gross[(c+1)%h]
        else:
            for i,v in V[c,k-1].items():
                parent=gross[c] if k==2 else V[c,k-2][i%(b//p)]
                assert sum(V[c,k][i+t*b] for t in range(p))==a*v-parent
                tests+=1
    assert all(sum(z)==0 for z in sums.values())
    ans=dict(trace=a,alpha=A,offset=ell,hecke=tests,levels={})
    # pi=3 +/- b sqrt(-2), N(pi)=p. v is the unit conjugate.
    if d==2:
        r=1 if p==11 else 2
        v=next(w%full for w in (3+r*s,3-r*s) if w%p)
        c0=pow(v,-2,full)
        e0=ind(c0)
        bad=sum(sum(V[0,2][(i+t*p)*c0**2%(p*p)] for t in range(p)) !=
                a*V[0,1][i*c0%p]-gross[0] for i in range(1,p))
        ans.update(c=c0,log_c=e0,unipotent_bad_hecke=bad)
    else:
        e0=0
    def layer(n,e,rev):
        older=shifted(sums[n],-e*n)
        newer=shifted(sums[n+1],-e*(n+1))
        return [((A*older[i%len(older)]-x if rev else A*x-older[i%len(older)])
                 *pow(A,-n-1,m))%m for i,x in enumerate(newer)]
    for n in range(1,N):
        r=p**n
        z=layer(n,0,False)
        y=polynomial(z,p,r)
        K=reflections(z,r)
        assert len(K)==1 and y[:2]==[0,0] and y[2]%p
        assert K[0] in reflections(sums[n+1])
        item=dict(theta=y,k=K[0],measure=[x%r for x in z])
        if n>1:
            assert K[0]%(r//p)==ans["levels"][n-1]["k"]
            item["controls"]={}
            for e in ([0,e0] if d==2 else [0]):
                for rev in (False,True):
                    x=layer(n,e,rev)
                    lo=layer(n-1,e,rev)
                    bad=[i for i,t in enumerate(lo) if (sum(x[i::len(lo)])-t)%m]
                    assert (not bad)==(not e and not rev)
                    q=dict(bad=bad,poly=polynomial(x,p,r))
                    if p==11 and d==2:
                        q["fits"]=compare(x,TABLE,p,r)
                    item["controls"][f"{e}_{int(rev)}"]=q
        ans["levels"][n]=item
    return ans


if __name__=="__main__":
    data=json.loads((HERE/"vertices.json").read_text())
    results={}
    for d,p,N in CASES:
        entry=analyze(data,d,p,N)
        results[f"{d}-{p}"]=entry
        print(d,p,{k:v for k,v in entry.items() if k!="levels"})
        for n,r in entry["levels"].items():
            print(n,r["theta"],r["k"],{k:(len(v["bad"]),v.get("fits")) for k,v in r.get("controls",{}).items()})
    (HERE/"theta.json").write_text(json.dumps(results,indent=1)+"\n")
