"""Recover a normalized, cusp-adjusted Manin cochain by certified period rounding.

Requires Python, NumPy and PARI/GP. See README.md for the bounds and conventions.
"""
import argparse
import json
import subprocess
import tempfile
import sys
from pathlib import Path
from math import factorial
import numpy as np
from periods import Cosets,split

HERE=Path(__file__).resolve().parent
N=194040
LEVELS=[(2,8),(3,9),(5,5),(7,49),(11,11)]
MODEL=[0,0,0,-456382227,-3752677112114]
OMEGA=0.016331925049980907
TAU=6.283185307179586


def coefficients(gp, length, work):
    a=np.memmap(work/"a.bin",dtype='int32',mode='w+',shape=length+1)
    a[0]=0
    cmds=f"""default(parisizemax,1700000000)
E=ellinit({MODEL});print([version(),ellmaninconstant(E,1)]);a=ellan(E,{length});
forstep(i=1,{length},50000,print(a[i..min(i+49999,{length})]))
quit
"""
    with subprocess.Popen([gp,"-fq"],stdin=subprocess.PIPE,stdout=subprocess.PIPE,
                          text=True,encoding="ascii") as proc:
        proc.stdin.write(cmds);proc.stdin.close()
        version=proc.stdout.readline().strip()
        if not version.endswith(", 1]"): raise ValueError(version)
        n=1
        for line in proc.stdout:
            chunk=np.fromstring(line.strip()[1:-1],sep=',',dtype=np.int32)
            assert len(chunk) and n+len(chunk)<=length+1
            a[n:n+len(chunk)]=chunk
            n+=len(chunk)
        assert n==length+1 and proc.wait()==0
    return a,version


def roots_of_unity(n):
    # Reduce exactly to the nearest quadrant. Horner evaluates sin and cos on |x|<=pi/4.
    ix=np.arange(n,dtype=np.int64)
    quadrant=(8*ix+n)//(2*n)
    x=((4*ix-quadrant*n).astype(np.float64)/n)*(TAU/4)
    z=x*x
    co=0.0
    si=0.0
    for k in reversed(range(10)):
        co=co*z+((-1)**k/factorial(2*k))
        si=si*z+((-1)**k/factorial(2*k+1))
    si=si*x
    cy=np.empty(n,dtype=np.complex128)
    for j,v in enumerate([co+1j*si,-si+1j*co,-co-1j*si,si-1j*co]):
        mask=quadrant%4==j
        cy[mask]=v[mask]
    return cy


def dft(x,roots,stride=1):
    n=x.shape[-1]
    if n==1: return x
    p=next(p for p in [2,3,5,7,11] if n%p==0)
    m=n//p
    sub=dft(x.reshape((*x.shape[:-1],m,p)).swapaxes(-1,-2),roots,stride*p)
    ans=np.empty(x.shape,dtype=np.complex128)
    col=np.arange(m,dtype=np.int64)
    for block in range(p):
        v=sub[...,0,:].copy()
        for t in range(1,p):
            v+=sub[...,t,:]*roots[((block*m+col)*t*stride)%len(roots)]
        ans[...,block*m:(block+1)*m]=v
    return ans


def series(c,coeff):
    v=np.zeros(c)
    mass=0.
    for block in range(6):
        lo=1+block*c
        x=np.arange(lo,lo+c,dtype=np.float64)
        b=coeff[lo:lo+c]/x
        mass+=float(np.abs(b).sum())
        y=(-TAU/64)*(x/c)
        t=0.
        for k in reversed(range(21)):
            t=t*y+(1/factorial(k))
        for _ in range(6): t=t*t
        v+=b*t
    assert mass<50000 # sum |a_n/n| before damping
    # Entries are indexed from n=1 in v; cyclically shift to n=0.
    ft=dft(np.roll(v,1).astype(np.complex128),roots_of_unity(c))
    return ft.real.copy(),mass


def rebuild(gp,output):
    if not __debug__: raise RuntimeError("assertions required")
    kmax=12
    cs=Cosets(LEVELS)
    with tempfile.TemporaryDirectory() as temp:
        work=Path(temp)
        av,version=coefficients(gp,6*kmax*N,work)
        ft={}
        max_mass=0.
        for k in range(1,kmax+1):
            rv,mass=series(k*N,av)
            print("Fourier grid",k,"of",kmax,"mass",mass,flush=True)
            ft[k]=rv
            max_mass=max(max_mass,mass)
        del av
        worst=0.
        def period(h):
            nonlocal worst
            answer=0
            for sign,(a,_,c,d) in split(N,h,kmax):
                assert c%N==0 and 1<=c//N<=kmax
                row=ft[c//N]
                x=(row[a%c]-row[d%c])/OMEGA
                nearest=round(x)
                gap=abs(x-nearest)
                worst=max(worst,gap)
                assert gap+0.001<0.5,(h,x,gap)
                answer+=sign*nearest
            return answer
        t_rows=[(j,period(h)) for j,h in cs.transitions('T')]
        endpoints=[None]*len(t_rows)
        for start in [cs.index(0,1),cs.index(1,0),*range(len(t_rows))]:
            if endpoints[start] is not None: continue
            endpoints[start]=0
            i=start
            while True:
                j,v=t_rows[i]
                y=endpoints[i]-v
                if endpoints[j] is not None:
                    assert j==start and endpoints[j]==y
                    break
                endpoints[j]=y
                i=j
        edges=[period(h)+endpoints[j]-endpoints[i] for i,(j,h) in enumerate(cs.transitions('S'))]
        # Store twice the real edge after enforcing the conjugation symmetry.
        twice=np.array([v+edges[cs.index(-c,d)] for v,(_,_,c,d) in zip(edges,cs.reps)],dtype=np.int32)
        for i,(_,_,c,d) in enumerate(cs.reps):
            assert twice[i]==-twice[cs.index(d,-c)]
            assert twice[i]+twice[cs.index(d,-c-d)]+twice[cs.index(-c-d,c)]==0
        assert twice[cs.index(0,1)]==0
        assert np.max(abs(twice))<32768
        output.write_bytes(twice.astype('<i2').tobytes())
        return dict(version=version,numpy=np.__version__,python=sys.version.split()[0],
                    transition_count=2*len(twice),edge_count=len(twice),max_abs_twice_edge=int(np.max(abs(twice))),
                    max_rounding_gap=worst,normalized_period_error_bound=0.001,
                    maximum_undamped_mass=max_mass,truncation_terms=6*kmax*N)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gp",default="gp")
    p.add_argument("--edges",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    args=p.parse_args()
    receipt=rebuild(args.gp,args.edges)
    args.receipt.write_text(json.dumps(receipt,indent=2)+"\n",encoding="ascii")
