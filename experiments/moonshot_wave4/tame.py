"""One independent tame computation per invocation. Only PARI and Python integers."""
import argparse
import hashlib
import json
import os
from fractions import Fraction as Q
from math import comb, isqrt, factorial, gcd
from pathlib import Path
import subprocess
from time import monotonic

HERE = Path(__file__).resolve().parent
START = monotonic()

# Model, rational rank, q -> upper bound for all prime conductors, grid for
# paired full-period values (0 requests a second backend, exact PARI symbols).
SMALL = {5:401}
R3 = {5:401, 7:401, 11:401, 13:401, 17:401, 19:401, 661:14543}
CASES = {
    "234446a1": ([1,-1,0,-79,289], 4, {5:61,7:113,11:199,13:157,17:211,19:229,157:1571}, 1),
    "196794cd1": ([1,-1,0,-672055191,-6705708066275], 1, SMALL, 29030400),
    "196794bj1": ([1,-1,0,234,256], 3, SMALL, 172800),
    "5077a1": ([0,0,1,-7,6], 3, R3, 0),
    "11197a1": ([1,-1,1,-6,0], 3, R3, 0),
    "16811a1": ([0,0,1,-1,6], 3, dict(R3), 0),
    "18562c1": ([1,0,1,-20,30], 3, dict(R3), 0),
    "18745a1": ([0,1,1,-146,636], 3, {21433:0}, 0),
    "1058d1": ([1,-1,0,-332311,-73733731], 0, SMALL, 0),
    "1058c1": ([1,0,1,0,2], 2, SMALL, 0),
    "17a1": ([1,-1,1,-1,-14], 0, {5:41}, 0),
    "20a1": ([0,1,0,4,4], 0, {7:113}, 0),
    "3264i2": ([0,-1,0,-289,289], 2, {5:101}, 0),
    "N3219": ([0,1,1,-16,-41], 0, SMALL, 0),
    "1141a1": ([1,0,0,-27,94], 2, SMALL, 0),
    "389a1": ([0,1,1,-2,0], 2, SMALL, 0),
    "37a1": ([0,0,1,-1,0], 1, {5:401,7:113}, 0),
    "1088j1": ([0,1,0,-25,39], 2, {5:101,11:199}, 0),
    "4123c1": ([0,1,1,-1373,19131], 2, {5:101,43:521}, 0),
}

def run_gp(program, stack=768):
    budget = 80-(monotonic()-START)
    assert budget > 0
    result = subprocess.run([os.environ.get("BSD_GP","gp"),"-fq","-s",f"{stack}M"],
        input="setrand(1);\n"+program+"\nprint(\"END\");\nquit;\n",
        capture_output=True, text=True, timeout=budget, cwd=HERE)
    lines = result.stdout.splitlines()
    if result.returncode or result.stderr.strip() or not lines or lines[-1]!="END":
        raise ValueError((result.returncode, result.stderr[:1500], result.stdout[-300:]))
    return lines[:-1]

def prime(n):
    return n>=2 and all(n%k for k in range(2,isqrt(n)+1))

# Intervals are closed, endpoints in units U^-1. Integer operations only.
U = 1 << 128
def ceildiv(n,d):
    return -((-n)//d)

def pi_bounds():
    def atan(x):
        h = sum(Q((-1)**k, (2*k+1)*x**(2*k+1)) for k in range(40))
        return h, h+Q(1,81*x**81)
    a,b = atan(5)
    c,d = atan(239)
    p = int(U*(16*a-4*d))
    assert U*(16*b-4*c) < p+1
    return p,p+1

PI,PIHI = pi_bounds()
assert 4**97*U < factorial(97) and (8**48 > (1<<67)*3**48)

def omega(model,disc):
    """Connected real period via a cubic root interval and two AGM sequences."""
    a,b,c,d,e = model
    A,B,C = a*a+4*b, 8*(a*c+2*d), 16*(c*c+4*e)
    def poly(t):
        return ((t+A*U)*t+B*U**2)*t+C*U**3
    R = U*(2+max(abs(A),abs(B),abs(C)))
    lo = (isqrt((A*A-3*B)*U*U)-A*U)//3 if disc>0 else -R
    hi = R
    assert poly(lo)<0<poly(hi) and (disc<0 or 3*lo+A*U>=0)
    while hi-lo>1:
        x=(lo+hi)//2
        if poly(x)<=0:
            lo=x
        else:
            hi=x
    sq = [lo*lo,hi*hi] + ([0] if lo<=0<=hi else [])
    u,v = sorted([2*A*lo*U,2*A*hi*U])
    lower = isqrt(3*min(sq)+u+B*U**2)
    upper = isqrt(3*max(sq)+v+B*U**2)+1
    def bound(t,root,up):
        x = isqrt(root*U)+up
        y = isqrt((3*t+A*U+2*root)*U)//2+up
        for _ in range(22):
            x,y = (x+y+up)//2, isqrt(x*y)+up
        return max(x,y) if up else min(x,y)
    small,big = bound(lo,lower,0),bound(hi,upper,1)
    assert 0<small<=big
    return 2*PI*U//big,ceildiv(2*PIHI*U,small)

def trig(lo,hi,cosine):
    """exp(-x) or cos(x) via interval Taylor degree 96 with Lagrange remainder."""
    assert 0<=lo<=hi<=4*U
    a=b=s=t=U
    for k in range(1,97):
        a,b=a*lo//(U*k),ceildiv(b*hi,U*k)
        if cosine and k%2:
            continue
        if k//(2 if cosine else 1)%2:
            s,t=s-b,t-a
        else:
            s,t=s+a,t+b
    return s-1,t+1

def cutoff(r,N):
    return 8*r*(isqrt(N)+1)

def paired(r,meta,an,D):
    """Return 2*Re(lambda)/Omega_full for 1 <= a <= (r-1)/2."""
    N,w = meta["N"],meta["w"]
    L,H = meta["omega"]
    T = cutoff(r,N)
    root=isqrt(N*U**2)
    x,y = trig(2*PI*U//(r*(root+1)),ceildiv(2*PIHI*U,r*root),False)
    assert 0<x<=y<U
    # Propagate the lower power and bound the sum of all errors analytically.
    bins=[0]*r
    power=U
    for n in range(1,T+1):
        power=power*x//U
        bins[n%r]+=an[n]*power//n
    co = [trig(2*PI*j//r,ceildiv(2*PIHI*j,r),True) for j in range(r//2+1)]
    delta=max(b-a for a,b in co)
    cos=[co[min(j,r-j)][0] for j in range(r)]
    # |a_n/n| <= 2. Power error <= n(y-x+1) ticks. Sum using
    # true cosines, then replace by their lower endpoints on computed bins.
    tail=ceildiv(2*T*U,2**67)
    err=T*(T+1)*(y-x+1)+T+ceildiv(sum(map(abs,bins))*delta,U)+1+tail
    F=[0]+[sum(h*cos[(a*j)%r] for j,h in enumerate(bins))//U for a in range(1,r//2+1)]
    out=[]
    worst=0
    for a in range(1,r//2+1):
        if gcd(a,r)>1:
            out.append(None)
            continue
        b=pow(N*a,-1,r)
        V=(2//meta["cinf"])*D
        z=V*(F[a]+w*F[min(b,r-b)])
        k=(2*z+L)//(2*L)
        radius=abs(z-k*L)+abs(k)*(H-L)+2*V*err
        assert 2*radius<L, (r,a,k,radius,L)
        worst=max(worst,radius)
        out.append(Q(k,D))
    return out,dict(terms=T, decay=[x,y], cos_width=delta, truncation_bound=tail,
                    error=err, worst_grid_radius=worst, half_step_floor=L//2)

def moments(q,r,g,vals,degree):
    buckets=[Q(0)]*q
    a=1
    seen=set()
    for i in range((r-1)//2):
        j=min(a,r-a)
        assert j not in seen
        seen.add(j)
        buckets[(-i)%q]+=vals[j-1]
        a=a*g%r
    assert a==r-1
    def red(h):
        return h.numerator*pow(h.denominator,-1,q)%q
    reduced=[red(v) for v in buckets]
    def expansion(s):
        return [sum(comb((s*j)%q,k)*h for j,h in enumerate(reduced))%q
                for k in range(min(q,max(6,degree+2)))]
    C,P=expansion(1),expansion(-1)
    assert C[:degree]==[0]*degree and P[degree]==(-1)**degree*C[degree]%q
    assert expansion(2)[degree]==pow(2,degree,q)*C[degree]%q
    return dict(bins=list(map(str,buckets)), mod_bins=reduced, c=C, direct=P)

def compute(label):
    model,degree,limits,D=CASES[label]
    basic = run_gp(f"""E=ellinit({model});G=ellglobalred(E);N=G[1];
print([version(),N,E.disc,ellrootno(E),G[3],elltors(E)[1],ellrank(E)[1..2],#ellisomat(E)[1]]);
print(vector(#G[4][,1],i,[G[4][i,1],G[4][i,2],valuation(E.disc,G[4][i,1]),G[5][i][4]]));
print(vector(1,i,ellap(E,5)));""")
    ver,N,disc,w,tam,tors,rk,iso=json.loads(basic[0])
    assert rk==[degree,degree]
    meta=dict(label=label,model=model,rank=degree,N=N,iso=iso,disc=disc,w=w,tam=tam,tors=tors,
              local=json.loads(basic[1]),a5=json.loads(basic[2])[0],cinf=2 if disc>0 else 1,
              pari=ver,limits=limits,grid=D)
    for name,q in (("18562c1",1553),("16811a1",2909),("18745a1",21433)):
        if name==label:
            limits[q]=next(r for r in range(2*q+1,100*q,2*q) if prime(r) and N%r)
    pairs=[(q,r) for q,top in limits.items() for r in range(2*q+1,top+1,2*q) if prime(r) and N%r]
    primes=sorted(set(r for q,r in pairs))
    common=f"""E=ellinit({model});L={primes};
for(i=1,#L,r=L[i];print([r,lift(znprimroot(r)),ellap(E,r),ellgroup(ellinit({model},r))]))"""
    data={}
    if D:
        meta.update(omega=omega(model,disc),scale=U,pi=[PI,PIHI])
        T=cutoff(max(primes),N)
        res=run_gp(common+f"\nprint(ellan(E,{T}));")
        an=[0]+json.loads(res.pop())
        assert len(an)==T+1 and all(type(h)==int and abs(h)<=2*n for n,h in enumerate(an))
        meta["coefficients_sha256"]=hashlib.sha256(','.join(map(str,an[1:])).encode()).hexdigest()
        meta["origin"]="0"
    else:
        res=run_gp(common+f"""
M=msfromell(E,1); u=M[1]; v=M[2]; c={meta['cinf']};
print(mseval(u,v,[oo,0])/c);
for(i=1,#L,r=L[i]; print(vector(r\\2,a,2*mseval(u,v,[oo,a/r])/c)))""", stack=4096 if N>16000 else 768)
        meta["origin"]=res[len(primes)]
        for r,line in zip(primes,res[len(primes)+1:],strict=True):
            data[r]=[Q(t.strip()) for t in line[1:-1].split(",")]
        res=res[:len(primes)]
    rows=[]
    for l,r in zip(res,primes,strict=True):
        if monotonic()-START>81:
            raise TimeoutError(label)
        rr,g,trace,grp=json.loads(l)
        assert rr==r
        if D:
            data[r],check=paired(r,meta,an,D)
        else:
            check={}
        v=data[r]
        assert len(v)==(r-1)//2 and sum(v)==(trace-2)*Q(meta["origin"])
        for a,h in enumerate(v,1):
            b=pow(N*a,-1,r)
            assert h==w*v[min(b,r-b)-1]
        for q,s in pairs:
            if r!=s:
                continue
            row=dict(q=q,r=r,g=g,trace=trace,group=grp,qrank=sum(n%q==0 for n in grp),
                     **moments(q,r,g,v,degree),**check)
            rows.append(row)
    return dict(meta=meta,rows=rows,paired={r:list(map(str,v)) for r,v in data.items()})

if __name__=="__main__":
    assert __debug__
    parser=argparse.ArgumentParser()
    parser.add_argument("label", choices=CASES)
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    obj=compute(args.label)
    dest=HERE/(args.label+".json")
    out=json.dumps(obj,separators=(",",":"))+"\n"
    if args.check:
        assert dest.read_text()==out
    else:
        dest.write_bytes(out.encode())
    print(args.label, len(obj["rows"]), "rows", sum(map(len,obj["paired"].values())),
          "pairs", "elapsed",round(monotonic()-START,2), "s")
