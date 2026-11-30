"""Certify two rank-two real BSD quotients. Python standard library and PARI/GP."""

import argparse
from dataclasses import dataclass
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial, isqrt
from pathlib import Path
import subprocess


CASES = {
    "194040.cu1": {
        "N": 194040, "a": [0, 0, 0, -456382227, -3752677112114],
        "basis": [(F(255990), F(129052966)), (F(618065, 16), F(385385049, 64))],
        "delta": 4260366878423040, "tam": 4, "tors": 2,
        "roots": [(F(-12334), F(-12334)), (F(-1233399, 100), F(-1233398, 100)), (F(24667), F(24668))],
        "bad": [2, 3, 5, 7, 11],
    },
    "53295337.a1": {
        "N": 53295337, "a": [1, -1, 0, 94, 9],
        "basis": [(F(0), F(3)), (F(8), F(31))],
        "delta": -53295337, "tam": 1, "tors": 1,
        "roots": [(F(-1), F(0))], "bad": [53295337],
    },
}

PLACES = 370
S = 10**PLACES


@dataclass(frozen=True)
class Ball:
    lo: int
    hi: int

    def __post_init__(self):
        assert self.lo <= self.hi

    def __add__(self, y):
        return Ball(self.lo+y.lo, self.hi+y.hi)

    def __sub__(self, y):
        return Ball(self.lo-y.hi, self.hi-y.lo)

    def __mul__(self, y):
        v = [a*b for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return Ball(min(v)//S, -(-max(v)//S))

    def __truediv__(self, y):
        assert y.lo > 0
        v = [(a*S,b) for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return Ball(min(a//b for a,b in v), max(-(-a//b) for a,b in v))

    def scale(self, n, d=1):
        assert d > 0
        a,b=sorted((self.lo*n,self.hi*n))
        return Ball(a//d, -(-b//d))

    def sqrt(self):
        assert self.lo >= 0
        y=isqrt(self.hi*S)
        return Ball(isqrt(self.lo*S), y+(y*y < self.hi*S))

    def trans(self, method):
        # Operands of exp/ln are increasing. scaleb is exact for the input
        # endpoint with this dynamic precision. Decimal exp and ln round correctly.
        with localcontext() as ctx:
            ctx.prec=max(PLACES+30, len(str(abs(self.lo)))+10, len(str(abs(self.hi)))+10)
            lo=getattr(Decimal(self.lo).scaleb(-PLACES),method)().next_minus().scaleb(PLACES)
            hi=getattr(Decimal(self.hi).scaleb(-PLACES),method)().next_plus().scaleb(PLACES)
            return Ball(int(lo.to_integral_value(rounding=ROUND_FLOOR)),int(hi.to_integral_value(rounding=ROUND_CEILING)))

    def pad(self, eps):
        return Ball(self.lo-eps,self.hi+eps)

    def decimal_bounds(self, digits):
        scale=10**(PLACES-digits)
        def show(n):
            s="-" if n<0 else ""
            a,b=divmod(abs(n),10**digits)
            return f"{s}{a}.{b:0{digits}d}"
        return [show(self.lo//scale),show(-(-self.hi//scale))]


def exact(x):
    x=F(x)
    return Ball(x.numerator*S//x.denominator,-(-x.numerator*S//x.denominator))


def pi_ball():
    def arctan(d):
        acc=exact(0)
        for k in range(320):
            acc=acc+exact(F((-1)**k,(2*k+1)*d**(2*k+1)))
        bound=exact(F(1,641*d**641))
        return Ball(acc.lo,acc.hi+bound.hi)
    return arctan(5).scale(16)-arctan(239).scale(4)


def b_invariants(a):
    a1,a2,a3,a4,a6=a
    b2,b4,b6=a1*a1+4*a2,a1*a3+2*a4,a3*a3+4*a6
    return b2,b4,b6,(b2*b6-b4*b4)//4


def period(curve, pi):
    b2,b4,b6,_=b_invariants(curve["a"])
    def cubic(x):
        return ((4*x+b2)*x+2*b4)*x+b6
    roots=[]
    for low,high in curve["roots"]:
        if low==high:
            assert cubic(low)==0
        else:
            assert cubic(low)*cubic(high)<0
            for _ in range(290):
                mid=(low+high)/2
                if cubic(low)*cubic(mid) < 0:
                    high=mid
                elif cubic(mid):
                    low=mid
                else:
                    low=high=mid
                    break
        roots.append(Ball(exact(low).lo,exact(high).hi))
    if curve["delta"]>0:
        lo,mid,hi=roots
        a,b=(hi-lo).sqrt(),(hi-mid).sqrt()
        fac=pi.scale(2)
    else:
        e,=roots
        d=((e*e).scale(3)+e.scale(b2,2)+exact(F(b4,2))).sqrt()
        k=(exact(1)+(e.scale(3)+exact(F(b2,4)))/d.scale(2)).scale(1,2)
        a,b=exact(1),k.sqrt()
        fac=pi/d.sqrt()
    for _ in range(14):
        a,b=(a+b).scale(1,2),(a*b).sqrt()
    return fac/Ball(b.lo,a.hi)


def add(p,q,a):
    if p is None or q is None:
        return q if p is None else p
    x,y=p
    z,w=q
    a1,a2,a3,a4,_=a
    if x==z and y+w+a1*x+a3==0:
        return None
    slope=(3*x*x+2*a2*x+a4-a1*y)/(2*y+a1*x+a3) if p==q else (w-y)/(z-x)
    xx=slope*slope+a1*slope-a2-x-z
    return xx,-(slope+a1)*xx-y+slope*x-a3


def arch_height(curve,p):
    a=curve["a"]
    a1,a2,a3,a4,a6=a
    x,y=p
    assert y*y+a1*x*y+a3*y==x*x*x+a2*x*x+a4*x+a6
    smooth=None
    for _ in range(curve["tam"]):
        smooth=add(smooth,p,a)
    x,y=smooth
    # Nonsingularity after clearing component groups prevents finite gcd
    # cancellation in every subsequent doubling (including reductions at 2).
    for prime in curve["bad"]:
        if x.denominator%prime==0:  # specializes to O
            assert y.denominator%prime==0
        else:
            xx=x.numerator*pow(x.denominator,-1,prime)%prime
            yy=y.numerator*pow(y.denominator,-1,prime)%prime
            assert (a1*yy-3*xx*xx-2*a2*xx-a4)%prime or (2*yy+a1*xx+a3)%prime
    b2,b4,b6,b8=b_invariants(a)
    H=max(4,abs(b2),abs(b4)*2,abs(b6)*2,abs(b8))
    # The 8x8 degree-seven homogeneous Sylvester map is invertible. Its
    # determinant is a nonzero integer, and each cofactor is <= 7! H^7.
    bound=8*factorial(7)*H**7
    def norm(u,v):
        def abs_bounds(z):
            return (0 if z.lo<=0<=z.hi else min(abs(z.lo),abs(z.hi)),max(abs(z.lo),abs(z.hi)))
        al,ah=abs_bounds(u)
        bl,bh=abs_bounds(v)
        return Ball(max(al,bl),max(ah,bh))
    u,v=exact(x.numerator),exact(x.denominator)
    size=norm(u,v)
    value=size.trans("ln")
    u,v=u/size,v/size
    for j in range(1,121):
        uu,uv,vv=u*u,u*v,v*v
        u,v=(uu*uu-(uu*vv).scale(b4)-(uv*vv).scale(2*b6)-(vv*vv).scale(b8),
             (uu*uv).scale(4)+(uu*vv).scale(b2)+(uv*vv).scale(2*b4)+(vv*vv).scale(b6))
        size=norm(u,v)
        value=value+size.trans("ln").scale(1,4**j)
        u,v=u/size,v/size
    return value.pad(exact(bound).trans("ln").scale(1,3*4**120).hi).scale(1,curve["tam"]**2)


def coefficient_list(curve, gp):
    # ellan returns exact Fourier coefficients of the weight-two newform.
    cmin=exact(6)/exact(curve["N"]).sqrt()
    max_n=220*S//cmin.lo+2
    program=f'default(parisizemax,500000000);\nE=ellinit({curve["a"]});\nprint(ellan(E,{max_n}));\n'
    res=subprocess.run([str(gp),"-fq"],input=program,capture_output=True,text=True,check=True)
    raw=res.stdout.strip()
    if not raw.startswith("[") or not raw.endswith("]"):
        raise RuntimeError(f"PARI output error: {res.stderr[:1000]}")
    co=[0]+[int(t) for t in raw[1:-1].split(",")]
    assert len(co)==max_n+1 and co[1]==1
    verify_first_coefficients(curve,co,2000)
    return co,sha256((",".join(map(str,co[1:]))+"\n").encode("ascii")).hexdigest()


def verify_first_coefficients(curve, co, limit):
    """Independent prime-field point counts and Euler factors, including bad primes."""
    a1,a2,a3,a4,a6=curve["a"]
    local=[0]*(limit+1)
    local[1]=1
    for prime in range(2,limit+1):
        if any(prime%d==0 for d in range(2,isqrt(prime)+1)):
            continue
        if prime==2:
            affine=sum((y*y+a1*x*y+a3*y-x**3-a2*x*x-a4*x-a6)%2==0
                       for x in range(2) for y in range(2))
        else:
            squares={r*r%prime for r in range(1,prime)}
            affine=0
            for x in range(prime):
                disc=((a1*x+a3)**2+4*(x**3+a2*x*x+a4*x+a6))%prime
                affine+=1 if disc==0 else (2 if disc in squares else 0)
        ap=prime-affine
        degree2=prime if curve["N"]%prime else 0
        power=prime
        previous,current=1,ap
        while power<=limit:
            local[power]=current
            previous,current=current,ap*current-degree2*previous
            power*=prime
    for n in range(2,limit+1):
        for p in range(2,isqrt(n)+1):
            if n%p==0:
                pp=1
                while n%(pp*p)==0:
                    pp*=p
                if pp!=n:
                    local[n]=local[pp]*local[n//pp]
                break
    assert local[1:]==co[1:limit+1]


def mellin(curve, pi, co):
    c=pi.scale(2)/exact(curve["N"]).sqrt()
    assert c.lo>8*S//10000 and c.hi<S//50
    decimal_precision=110
    base=10**decimal_precision
    unit=S//base
    total=exact(0)
    for k in range(1,417):
        u=exact(F(k,32))
        t=u.trans("exp")
        decay=c*t
        r=decay.scale(-1).trans("exp")
        assert r.hi < 9993*S//10000
        m=220*S//decay.lo+1
        assert m<len(co)
        rq=r.lo//unit
        assert 0<=rq and r.hi-rq*unit<=2*unit
        value=0
        for n in range(m,0,-1):
            value=((value+co[n]*base)*rq)//base
        # |d(sum a_n*q^n)/dq| <= 2(1+r)/(1-r)^3 and |q-r|<=2/base.
        # Each Horner multiply adds <1/base absolute error.
        ferr=(m+25000000000)*unit
        v=Ball(value*unit-ferr,value*unit+ferr)
        total=total+u*u*t*v
    return (c*total).scale(1,32).pad(S//10**67)


def calculate(label,gp,pi):
    info=CASES[label]
    p,q=info["basis"]
    heights=[arch_height(info,v) for v in [p,q,add(p,q,info["a"])]]
    hp,hq,hs=heights
    cross=(hs-hp-hq).scale(1,2)
    R=hp*hq-cross*cross
    omega=period(info,pi)
    co,checksum=coefficient_list(info,gp)
    lead=mellin(info,pi,co)
    quotient=lead.scale(info["tors"]**2)/(R*omega).scale(info["tam"])
    assert quotient.hi-quotient.lo<S//10**64
    return {
        "model":info["a"],"conductor":info["N"],"discriminant":info["delta"],
        "basis":[[str(x),str(y)] for x,y in info["basis"]],
        "tamagawa_product":info["tam"],"torsion_order":info["tors"],
        "coefficients_count":len(co)-1,"coefficients_sha256":checksum,
        "independent_point_count_coefficients_checked":2000,
        "heights_P_Q_PplusQ":[h.decimal_bounds(65) for h in heights],
        "regulator":R.decimal_bounds(64),"full_period":omega.decimal_bounds(64),
        "L_second_derivative_over_2":lead.decimal_bounds(64),
        "real_BSD_quotient":quotient.decimal_bounds(62),
    }


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to retain the certificate checks.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",required=True,type=Path)
    parser.add_argument("--label",choices=CASES)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    pi=pi_ball()
    data={k:calculate(k,args.gp,pi) for k in ([args.label] if args.label else CASES)}
    out=json.dumps(data,indent=2)+"\n"
    if args.output:
        args.output.write_text(out,encoding="utf-8")
    print(out,end="")
