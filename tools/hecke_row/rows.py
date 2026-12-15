"""Farey/Hecke row transport at arbitrary level and direct GP control."""
from functools import lru_cache
import json
from math import gcd
from pari import require


def projective(c, d, factors):
    # In each local ring, at least one coordinate is a unit. Prefer c.
    return tuple(d*pow(c,-1,m) % m if c%ell else m+c*pow(d,-1,m) % m
                 for ell,m in factors)


def farey(a, m):
    require(m>0 and 0<=a<m, "noncanonical cusp")
    x,y,z,w,sign = 0,1,1,0,1
    while m:
        k,a,m = a//m,m,a%m
        u,v = x+k*z,y+k*w
        yield (sign*z,u,sign*w,v)
        x,y,z,w,sign = z,w,u,v,-sign


class Edge:
    def __init__(self, lift, data, p, q):
        self.lift = lift
        den,s,B = data
        self.p = p
        self.s = s*pow(den,-1,q) % q
        self.B = [x*pow(den,-1,p)%p for x in B]
        self.U = sum(self.B)%p
        self.J = sum(i*b for i,b in enumerate(self.B[:-1]))%p
        self.H = {}

    def moment(self, g, N):
        a,b,c,d = g
        x,y,z,w = self.lift
        A,B,C,D = a*w-b*z,b*x-a*y,c*w-d*z,d*x-c*y
        require(C%N==0 and A*D-B*C==1, "coset transport failed")
        p = self.p
        if C%p==0:
            return (A*self.J-B*(self.U-self.B[-1])) * pow(D,-1,p) % p
        h = pow(C,-1,p)
        pole = D*h%p
        if pole not in self.H:
            self.H[pole] = sum(b*pow(u-pole,-1,p) for u,b in enumerate(self.B[:-1])
                               if u!=pole)%p
        return (-A*h*(self.U-self.B[pole])-h*h*self.H[pole])%p


def exact_rows(gp, curve, p, k, m):
    """Only materialize the cosets actually used. GP constructs the full space."""
    N = curve["conductor"]
    factors = [(ell,ell**e) for ell,e in curve["factors"]]
    key = lambda g: projective(g[2],g[3],factors)
    lifts = {}
    for depth in range(m+1,m+k+1):
        modulus = p**depth
        require(gcd(modulus,N)==1, "bad denominator")
        for a in range(1,modulus):
            if a%p:
                for g in farey(a,modulus):
                    lifts.setdefault(key(g),g)
    commands = [f'S=start_symbols({curve["model"]},{p});']
    commands.extend(f"edge(S,{list(g)},{p});" for g in lifts.values())
    den,*out = gp.run("\n".join(commands))
    require(den.startswith("den ") and len(out)==len(lifts), "incomplete row table")
    edges = {}
    for (index,g),line in zip(lifts.items(),out):
        require(line.startswith("row "), "unrecognized GP row")
        edges[index] = Edge(g,json.loads(line[4:]),p,p**k)

    @lru_cache(maxsize=None)
    def row(a, depth):
        s = h = 0
        for g in farey(a,p**depth):
            edge = edges[key(g)]
            s += edge.s
            if depth==m+k:
                h += edge.moment(g,N)
        return s%(p**k), h%p

    return row, dict(method="exact", plus_denominator=int(den[4:]),
                     hecke_traces=len(edges), evenness_pairs=len(edges)*(p+2))


def direct(gp,curve,p,k,m,ia):
    """Full depth, independent enumeration by Teichmueller lift and gamma."""
    d = m+k+1
    q = p**k
    N = curve["conductor"]
    require(gcd(p,N)==1, "bad denominator")
    vals = {j:[0]*p**j for j in (d-1,d)}
    program = f'S=start_symbols({curve["model"]},{p});\n'
    program += f'for(j={d-1},{d},for(a=1,{p}^j-1,if(a%{p},v=mseval(S[1],S[2],[oo,a/{p}^j]);print([numerator(v),denominator(v)]))));'
    den,*values = gp.run(program)
    require(den.startswith("den "), "missing direct denominator")
    it = iter(values)
    for layer in vals.values():
        for a in range(1,len(layer)):
            if a%p:
                num,denom = json.loads(next(it))
                layer[a] = num*pow(denom,-1,q)%q
    require(next(it,None) is None, "extra symbols")
    M = p**d
    scale = pow(ia,d,q)*pow(curve["components"],-1,q)%q
    teich = [pow(a,M//p,M) for a in range(1,p)]
    g = 1
    for y in range(M//p):
        w = 0
        for a in teich:
            x = a*g%M
            w += vals[d][x]-ia*vals[d-1][x%(M//p)]
        yield y,scale*w%q
        g = g*(p+1)%M
