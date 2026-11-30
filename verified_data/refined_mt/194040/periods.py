"""Compute exact real periods of Gamma_0(N) transitions for a Manin table."""
from math import gcd, prod
from itertools import product


class Cosets:
    def __init__(self, levels):
        self.levels = levels
        self.N = prod(m for p,m in levels)
        self.dims = [m+m//p for p,m in levels]
        self.look = []
        for p,m in levels:
            inv = [pow(i,-1,m) if i%p else None for i in range(m)]
            self.look.append([[y*inv[x]%m if x%p else m+(x*inv[y]%m)//p
                               if y%p else -1 for y in range(m)] for x in range(m)])
        # Primitive lifts are sought in the determinant-N lattice of each line.
        self.reps = []
        for coords in product(*(range(d) for d in self.dims)):
            A=B=0
            for v,(p,m) in zip(coords,levels):
                e=self.N//m*pow(self.N//m,-1,m)
                x,y=(1,v) if v<m else (p*(v-m),1)
                A+=e*x
                B+=e*y
            h=gcd(B,self.N)
            L=self.N//h
            t=A*pow(B//h,-1,L)%L
            # The lattice also imposes primitivity modulo factors dividing h.
            u,v=(L,0),(t,h)
            while True:
                if sum(z*z for z in v)<sum(z*z for z in u):
                    u,v=v,u
                a=u[0]**2+u[1]**2
                b=u[0]*v[0]+u[1]*v[1]
                k=(2*b+a)//(2*a)
                if 2*abs(b)<=a: break
                v=(v[0]-k*u[0],v[1]-k*u[1])
            if gcd(*u)==1: c,d=u
            else:
                for k in range(max(8,self.N)):
                    for n in {k,-k}:
                        c,d=v[0]+n*u[0],v[1]+n*u[1]
                        if gcd(c,d)==1: break
                    else: continue
                    break
            if c<0 or (c==0 and d<0): c,d=-c,-d
            if c:
                a=pow(d,-1,c)
                b=(a*d-1)//c
            else: a,b=1,0
            assert a*d-b*c==1 and self.index(c,d)==len(self.reps)
            self.reps.append((a,b,c,d))

    def index(self,c,d):
        n=0
        for (_,m),l,dim in zip(self.levels,self.look,self.dims):
            n=n*dim+l[c%m][d%m]
        return n

    def transitions(self,kind):
        for a,b,c,d in self.reps:
            if kind=='T': b,d=a+b,c+d
            elif kind=='S': a,b,c,d=b,-a,d,-c
            j=self.index(c,d)
            A,B,C,D=self.reps[j]
            yield j,(a*D-b*C,-a*B+b*A,c*D-d*C,-c*B+d*A)


def inverse(h):
    a,b,c,d=h
    return (d,-b,-c,a)


def mul(h,u):
    a,b,c,d=h
    A,B,C,D=u
    return (a*A+b*C,a*B+b*D,c*A+d*C,c*B+d*D)


def split(N,h,limit=12):
    """Factor a period additively into matrices with small lower-left entry."""
    sign=1
    while h[2]:
        if h[2]<0: h=tuple(-v for v in h)
        a,b,c,d=h
        t=c//N
        if t<=limit:
            yield sign,h
            return
        best=(t,)
        for s,H in ((1,h),(-1,tuple(-v for v in inverse(h)))):
            for k in range(1,limit+1):
                m=H[0]*k//t
                for A in (m,m+1):
                    target=abs(t*A-H[0]*k)
                    if target<best[0] and gcd(A,N*k)==1:
                        best=(target,s,H,A,k)
        if len(best)==1:
            yield sign,h
            return
        _,s,h,A,k=best
        sign*=s
        C=k*N
        D=pow(A,-1,C)
        gen=(A,(A*D-1)//C,C,D)
        yield sign,gen
        h=mul(inverse(gen),h)
