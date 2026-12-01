"""Replay global, residual Selmer and conductor-27 inputs to Kurihara's bound."""
import argparse
from fractions import Fraction as F
from math import factorial, isqrt
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
Q3 = HERE.parents[1] / "nontrivial_sha" / "q3"
N = 53295337
M = 27
S = 10**20
COUNT = 600000


def run_gp(executable, text, cwd, timeout):
    run = subprocess.run([str(executable), "-fq", "-s", "256000000"], input=text,
                         text=True, capture_output=True, cwd=cwd, timeout=timeout,
                         check=True)
    if any("***" in line and "Warning: new maximum" not in line for line in run.stderr.splitlines()):
        raise RuntimeError(run.stderr)
    if any(marker in run.stderr for marker in ("at top-level", "error(", "syntax error")):
        raise RuntimeError(run.stderr)
    return run.stdout


def check_global(gp):
    commands = """
E=ellinit([1,-1,0,94,9]); N=53295337; D=ellglobalred(E); L=elllocalred(E,N);
if(!isprime(N) || E.disc!=-N || D[1]!=N || D[3]!=1 || L[1]!=1 || L[2]!=5 || L[4]!=1,error("bad fibre"));
print([E.disc,D[1],L[1],L[2],L[4],ellrootno(E),elltors(E)[1],ellrank(E)[1..2]]);
for(i=1,2,p=[2,3][i]; n=1+sum(x=0,p-1,sum(y=0,p-1,(y^2+x*y-x^3+x^2-94*x-9)%p==0)); print([p,n,ellap(E,p)]);if(n!=p+1-ellap(E,p),error("point count")));
print(lift(polrootsmod(x^2-ellap(E,2)*x+2,3)));
for(i=1,12,q=[2,3,5,7,11,13,17,19,37,43,67,163][i];forprime(l=2,200,if(l!=q && #polrootsmod(x^2-ellap(E,l)*x+l,q)==0,print([q,l,ellap(E,l)]);break)));
"""
    a = [json.loads(row) for row in run_gp(gp, commands, HERE, 60).replace("~","").splitlines()]
    assert a[:4] == [[-N,N,1,5,1,1,1,[2,2]],[2,2,1],[3,4,0],[]]
    assert [row[0] for row in a[4:]] == [2,3,5,7,11,13,17,19,37,43,67,163]
    return {"global":[*a[0]], "point_counts_and_traces":a[1:3],
            "charpoly_roots_mod_3":a[3], "isogeny_obstructions":a[4:]}


def check_selmer(gp):
    output = run_gp(gp, (Q3 / "lower_certificate.gp").read_text("ascii"), Q3, 60)
    assert "Lower-certificate arithmetic verified." in output
    source = """
f=y^8-4*y^7+7*y^6-7*y^5+1693*y^4-3379*y^3+6040*y^2-4351*y-236639;
K=nfinit(f); U=Mod(y,f); w=2*U-1; X=w^2/3; Y=(3*X^2+1501)/(2*w);
read("explicit_elements.gp");
elements=[24-Y-w*(-1-X),280-Y-w*(31-X),A1,A2];
row(l,u)={my(D=idealprimedec(K,l),pr,g,z,r,lg);for(i=1,#D,if(D[i].f==1 && lift(nfmodpr(K,U,D[i]))==u,pr=D[i];break)); z=vecmin(select(x->x>1,Vec(lift(polrootsmod(x^3-1,l)))));g=2;while(lift(Mod(g,l)^((l-1)/3))!=z,g++);r=vector(4);for(i=1,4,lg=select(k->nfislocalpower(K,pr,elements[i]/g^k,3),[0,1,2]);if(#lg!=1,error("local character"));r[i]=lg[1]);return(r)};
points=[[13,0],[31,14],[193,4],[769,181]];
V=Mat(vector(4,i,row(points[i][1],points[i][2])~))~;
print(vector(4,i,Vec(V[i,]))); print(matdet(V)); print(vector(4,i,ellgroup(ellinit([1,-1,0,94,9],points[i][1]))));
"""
    vals=[json.loads(row) for row in run_gp(gp, source, Q3, 24).splitlines()]
    assert vals[0] == [[1,2,0,1],[1,0,0,1],[1,0,2,0],[0,2,1,2]] and vals[1]%3==2
    return {"membership_replay":output.splitlines(), "primes":[13,31,193,769],
            "octic_roots_mod_prime":[0,14,4,181], "four_rows":vals[0],
            "determinant":vals[1], "local_finite_groups":vals[2]}


def ceil(x):
    return -((-x.numerator)//x.denominator)


def atan_partial(x,n):
    return sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n))


def constants():
    # Machin, with alternating error controlled by the next term.
    lo = 16*atan_partial(F(1,5),16)-4*atan_partial(F(1,239),7)
    hi = 16*atan_partial(F(1,5),17)-4*atan_partial(F(1,239),6)
    center=F(314159265359,10**11)
    assert center-F(1,10**11)<lo<hi<center+F(1,10**11)
    sq = isqrt(N*S*S)
    xlo = 2*lo*S/(M*(sq+1))
    xhi = 2*hi*S/(M*sq)
    def exp_partial(x,deg):
        return sum((-x)**k/factorial(k) for k in range(deg+1))
    zlo = (S*exp_partial(xhi,7)).__floor__()
    zhi = ceil(S*exp_partial(xlo,8))
    weights=[]
    for j in range(M):
        k = min(j,M-j)
        t = 2*center*k/M
        value=sum((-1)**i*t**(2*i)/factorial(2*i) for i in range(17))
        # Lipschitz constant 1, followed by Taylor through degree 33.
        error=F(1,10**11)+F(4**34,factorial(34))
        weights.append(((S*(value-error)).__floor__(),ceil(S*(value+error))))
    return zlo,zhi,weights


def signed(gp):
    zlo,zhi,weights=constants()
    coeff=json.loads(run_gp(gp,f'print(ellan(ellinit([1,-1,0,94,9]),{COUNT}));\n',HERE,50))
    assert len(coeff)==COUNT
    sums=[[0,0] for _ in range(M)]
    plo=phi=S
    for n,an in enumerate(coeff,1):
        plo=(plo*zlo)//S
        phi=-((-phi*zhi)//S)
        l,h=sorted((an*plo,an*phi))
        sums[n%M][0]+=l//n
        sums[n%M][1]+=-((-h)//n)
    # For each cosine series, Deligne and d(n)<=2 sqrt(n) give |a_n|<=2n.
    # phi/S encloses z^COUNT from above. Both cosine series occur in a symbol.
    tail=F(4*phi,S-zhi)
    omega_interval=json.loads((Q3.parent/"intervals"/"53295337.a1.json").read_text())["53295337.a1"]["full_period"]
    omega_lo,omega_hi=map(F,omega_interval)
    bounds=[]
    digits=[]
    for j in range(9):
        a=pow(4,j,M)
        b=-pow(a*N,-1,M)%M
        sumslo=sumshi=0
        for m,(l,h) in enumerate(sums):
            wlo,whi=[sum(t) for t in zip(weights[m*a%M],weights[m*b%M])]
            products=[v*w for v in (l,h) for w in (wlo,whi)]
            sumslo+=min(products)
            sumshi+=max(products)
        al=2*(F(sumslo,S*S)-tail)
        ah=2*(F(sumshi,S*S)+tail)
        fractions=[v/w for v in (al,ah) for w in (omega_lo,omega_hi)]
        low,high=min(fractions),max(fractions)
        assert ceil(low)==high.__floor__()
        digits.append(ceil(low))
        bounds.append([(low*10**7).__floor__(),ceil(high*10**7)])
    assert digits==[1,0,0,-2,0,0,1,0,0]
    from math import comb
    tvec=[sum(digits[j]*comb(j,h) for j in range(h,9))%3 for h in range(9)]
    assert tvec==[0,0,0,0,0,0,1,0,0]
    return {"terms":COUNT, "z_times_scale_bounds":[zlo,zhi], "scale":S,
            "bounds_in_units_1e_minus_7":bounds,"doubled_symbols":digits,"theta_mod_3_in_T":tvec}


if __name__ == "__main__":
    args=argparse.ArgumentParser()
    args.add_argument("kind",choices=["global","selmer","signed"])
    args.add_argument("gp",type=Path)
    options=args.parse_args()
    print(json.dumps({"global":check_global,"selmer":check_selmer,"signed":signed}[options.kind](options.gp),indent=2))
