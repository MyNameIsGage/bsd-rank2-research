"""Batched unitary-cusp Fourier rows with integer error bounds.

The grid proof here is for squarefree conductor only. No floating point
participates in choosing a rational symbol. See GUIDE.md for the bounds.
"""
from fractions import Fraction
from math import gcd, isqrt
import json
from pari import require

S = 1 << 104


def arctan_pair(n):
    # Alternating brackets for atan(1/n).
    total = sum(Fraction((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(32))
    return total,total+Fraction(1,65*n**65)


a,b = arctan_pair(5)
c,d = arctan_pair(239)
PI = int((16*a-4*d)*S)
require((16*b-4*c)*S<PI+1, "pi enclosure")


def period_interval(curve):
    """Enclose connected period in units of 1/S. Cubic variable t=4x."""
    a1,a2,a3,a4,a6 = curve["model"]
    A,B,C = a1*a1+4*a2, 8*(a1*a3+2*a4), 16*(a3*a3+4*a6)
    def poly(x):
        return ((x+A*S)*x+B*S*S)*x+C*S**3
    R = (2+max(abs(A),abs(B),abs(C)))*S
    lo,hi = -R,R
    if curve["discriminant"]>0:
        lo = (isqrt((A*A-3*B)*S*S)-A*S)//3
        require(3*lo+A*S>=0,"critical point")
    require(poly(lo)<0<poly(hi),"largest root bracket")
    while hi-lo>1:
        mid = (lo+hi)//2
        if poly(mid)>0:
            hi = mid
        else:
            lo = mid
    # Enclose P'(root) and 3*root+A by interval arithmetic.
    x,y = 2*A*lo*S,2*A*hi*S
    low2 = 0 if lo<=0<=hi else min(lo*lo,hi*hi)
    L = 3*low2+min(x,y)+B*S*S
    H = 3*max(lo*lo,hi*hi)+max(x,y)+B*S*S
    require(L>0, "period root too close to a double root")
    l,h = isqrt(L),isqrt(H)+1
    require(3*lo + A*S + 2*l > 0, "period AGM bracket")
    a_lo, a_hi = isqrt(l*S), isqrt(h*S)+1
    b_lo, b_hi = isqrt((3*lo+A*S+2*l)*S)//2, isqrt((3*hi+A*S+2*h)*S)//2+1
    # AGM is increasing in both inputs. Round both means in the same
    # direction on each side, since both feed the next iteration.
    s, t = sorted((a_lo, b_lo))
    u, v = sorted((a_hi, b_hi))
    for _ in range(32):
        s, t = isqrt(s*t), (s+t)//2
        u, v = isqrt(u*v-1)+1, (u+v+1)//2
    require(0 < s <= t and 0 < u <= v and s <= v, "AGM bracket")
    return 2*PI*S//v, 2*(PI+1)*S//s+1


def series(x, cosine):
    """Scaled exp(-x) or cos(x), with x itself scaled by S."""
    term = total = S
    for j in range(1,71):
        term = term*x//(j*S)
        if not term:
            break
        if not cosine or j%2==0:
            total += (-term if (j//(2 if cosine else 1))%2 else term)
    return total


def evaluate_grid(m,N,sign,an,grid,omega):
    """Return every unitary symbol at this denominator, times grid."""
    require(gcd(m,N)==1, "nonunitary cusp")
    cutoff = 4*m*(isqrt(N)+1)
    decay = series(2*PI*S//(m*isqrt(N*S*S)),False)
    require(0<decay<S,"Fourier ratio")
    buckets = [0]*m
    power = S
    for n in range(1,cutoff+1):
        power = (power*decay)>>104
        buckets[n%m] += an[n]*power//n
    cos = [series(2*PI*min(j,m-j)//m,True) for j in range(m)]
    # Compute the positive and negative representatives separately.
    F = [sum(x*cos[(j*a)%m] for j,x in enumerate(buckets))//S
         if gcd(a,m)==1 else None for a in range(m)]
    # Each series has truncation error < 2*cutoff/2^36.
    err = (1<<20)*(cutoff+1)**2 + 2*cutoff*(S>>36)
    low,high = omega
    out = [None]*m
    worst = 0
    for a,f in enumerate(F):
        if f is None:
            continue
        dual = pow(N*a,-1,m)
        target = grid*(f+sign*F[dual])
        z = (2*target+low)//(2*low)
        residual = abs(target-z*low)+abs(z)*(high-low)+2*grid*err
        require(2*residual<low,"ambiguous Fourier rounding, use --engine exact")
        worst = max(worst,(10**9*residual+low-1)//low)
        out[a] = z
    for a,v in enumerate(out):
        require(v==out[-a%m],"Fricke evenness")
    return out,worst


def fricke_rows(gp,curve,p,k,m):
    N = curve["conductor"]
    require(all(e==1 for _,e in curve["factors"]), "Fricke grid requires squarefree N")
    grid = 2*curve["torsion"]*curve["isogeny_lcm"]
    require(grid%p, "p divides the rounding denominator, use --engine exact")
    last = m+k+1
    bound = 4*p**last*(isqrt(N)+1)
    omega = period_interval(curve)
    require(omega[0]>0,"real period")
    line, = gp.run(f'print(ellan(ellinit({curve["model"]}),{bound}));')
    an = [0]+json.loads(line)
    require(len(an)==bound+1,"coefficient count")
    values, worst = [],0
    for depth in range(last+1):
        layer,error = evaluate_grid(p**depth,N,curve["root_number"],an,grid,omega)
        values.append(layer)
        worst = max(error,worst)
    traces = 0
    ap = curve["trace"]
    require(sum(x or 0 for x in values[1])==(ap-2)*values[0][0],"depth-one trace")
    for depth in range(1,last):
        M = p**depth
        for a in range(1,M):
            if a%p:
                lhs = sum(values[depth+1][a+t*M] for t in range(p))
                rhs = ap*values[depth][a]-values[depth-1][a%(M//p)]
                require(lhs==rhs,"exact Fricke Hecke trace")
                traces += 1
    inv = pow(grid,-1,p**k)

    def row(a,depth):
        H = 0
        if depth==last-1:
            H = sum(t*values[last][a+t*p**depth] for t in range(p))
        return values[depth][a]*inv%(p**k),H*inv%p

    return row,dict(method="fricke",grid=grid,omega_interval=list(omega),scale=S,
                    max_grid_error_billionths=worst, coefficients_used=bound,
                    hecke_traces=traces+1, evenness_pairs=(p**last-1)//2)
