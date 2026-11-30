"""Recover prime-level Manin edges by exact real cyclic convolution, then sum paths.

First run prime_traces.py with the same cache directory. The cache is disposable.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as c
from fractions import Fraction as Q
import hashlib
import json
from math import comb, factorial, isqrt
from pathlib import Path
import platform
import sys
import tempfile

from prime_traces import N, LAST, STEP, chunks, trace_file

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
sys.path.insert(0, str(DATA / "prime16231"))
sys.path.insert(0, str(DATA / "ota_audit"))
from finite_layer import compile_native
from benchmark_moments import period_interval

H=(N-1)//2
M=2**26
PRIMES=(2013265921,1811939329)
GEN=5  # verified below
U=c.c_uint32
I=c.c_int32
L=c.c_int64
D=c.c_double
V=c.c_void_p


def factors(n):
    ans=[]
    for d in range(2,isqrt(n)+1):
        if n%d==0:
            ans.append(d)
            while n%d==0:
                n//=d
    return ans+[n] if n>1 else ans


def prime(n):
    return all(n%j for j in range(2,isqrt(n)+1))


def signature(lib,name,args,result):
    fn=getattr(lib,name)
    fn.argtypes=args
    fn.restype=result


def trace_inputs(cache,lib):
    a=(I*(LAST+1))()
    digest=hashlib.sha256()
    count=0
    for start in chunks():
        buf=trace_file(cache,start).read_bytes()
        digest.update(buf)
        traces=(c.c_int16*(len(buf)//2)).from_buffer_copy(buf)
        stop=min(start+STEP,LAST)
        spf=(c.c_uint16*(stop-start))()
        if lib.coefficients(start,stop,traces,len(traces),a,spf)!=len(traces):
            raise ArithmeticError("Prime count or Hecke recurrence overflow")
        count+=len(traces)
    # The historical independent point-count and archival PARI comparison use
    # comma-separated, newline-terminated coefficients; reproduce its entire prefix.
    interval=json.loads((DATA/"nontrivial_sha/intervals/53295337.a1.json").read_bytes())["53295337.a1"]
    nref=interval["coefficients_count"]
    return a,dict(prime_count=count,prime_trace_i16_sha256=digest.hexdigest(),
                  prefix_count=nref,prefix_sha256=interval["coefficients_sha256"])


def convolution(lib,a,b,p,g,pool,workers):
    x=(U*M)()
    y=(U*M)()
    tw=(c.c_uint64*M)()
    lib.load_inputs(a,b,p,x,y)
    for inverse in (0,1):
        assert lib.roots(p,g,inverse,tw)
        exponents=range(26) if inverse else reversed(range(26))
        for level in exponents:
            h=1<<level
            jobs=[pool.submit(lib.stage,v,p,h,tw,inverse,(M//2)*i//workers,
                              (M//2)*(i+1)//workers)
                  for v in ((x,) if inverse else (x,y)) for i in range(workers)]
            for job in jobs:
                job.result()
        if not inverse:
            lib.product(x,y,p)
    out=(U*H)()
    lib.cycle(x,p,out)
    return out


def calculate(cache,lib,workers):
    assert sys.byteorder=="little" and prime(N)
    assert all(pow(GEN,(N-1)//f,N)!=1 for f in factors(N-1))
    assert 2*H<=M and all(prime(p) and (p-1)%M==0 for p in PRIMES)
    coeff,stats=trace_inputs(cache,lib)
    # Match the archived encoding (see intervals/certify.py).
    nref=stats["prefix_count"]
    enc=(','.join(map(str,coeff[1:nref+1]))+'\n').encode()
    assert hashlib.sha256(enc).hexdigest()==stats["prefix_sha256"]
    print("Hecke coefficients checked",flush=True)
    folded=(D*(H+1))()
    lib.fold(coeff,folded)
    del coeff
    a=(L*H)()
    b=(I*H)()
    norm=lib.pack(GEN,folded,a,b)
    assert norm>0 and 2*norm*(2**17)<PRIMES[0]*PRIMES[1]
    del folded
    # One R(t) error, excluding the common zero-frequency term that cancels.
    # |a_n|/n <= 2, 2 sum exp(-2pi n/N) <= N/3.
    # Taylor/root floating error < 1e-11 relative for the folded weights,
    # cosine absolute error < 1e-12 (see report). Quantization is nearest.
    assert sum(Q(25**i,factorial(i)) for i in range(90))>70_000_000_000
    error=Q(N,3*70_000_000_000)+Q(N,3*10**11)+Q(H,2*2**30)+Q(norm,2**30)*(Q(1,2*2**17)+Q(1,10**12))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        mods=[]
        for p,g in zip(PRIMES,(31,13)):
            mods.append(convolution(lib,a,b,p,g,pool,workers))
            print("Convolution complete",p,flush=True)
    del a,b
    omega=period_interval()
    edge=(c.c_int8*N)()
    inv=(U*N)()
    coords=(L*(H+1))()
    distance=lib.edges(*mods,*PRIMES,GEN,float(omega[0]),coords,edge,inv)
    radius=4*error/omega[0]+Q(1,10**7)
    assert distance+float(radius)<0.5
    stats.update(transform_primes=PRIMES,level_generator=GEN,transform_length=M,
                 fourier_last=LAST,integer_l1_norm=norm,
                 max_distance_to_rounded_edge=distance,edge_radius_upper=float(radius)+1e-12,
                 paired_edge_sha256=hashlib.sha256(edge).hexdigest(),
                 omega_interval=["1.2053311470355926288757","1.2053311470355926288758"])
    print("All paired edges isolated",stats,flush=True)
    return edge,inv,stats


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    parser.add_argument("--workers",type=int,default=6)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
        path,_,cc=compile_native(td,str(HERE/"transform.c"))
        lib=c.CDLL(str(path))
        for name,argspec,result in [
            ("coefficients",[I,I,V,I,V,V],I),("fold",[V,V],None),("pack",[I,V,V,V],c.c_uint64),
            ("load_inputs",[V,V,U,V,V],None),("roots",[U,U,I,V],I),
            ("stage",[V,U,U,V,I,U,U],None),("product",[V,V,U],None),
            ("cycle",[V,U,V],None),("edges",[V,V,U,U,U,D,V,V,V],D),
            ("bins",[U,U,U,V,V,V],None)]:
            signature(lib,name,argspec,result)
        edge,inv,stats=calculate(args.cache,lib,args.workers)
        result=[]
        historical=json.loads((DATA/"ota_audit/benchmark_receipt.json").read_bytes())["rows"]
        data=[dict(q=3,r=x["r"],g=x["g"],prior_bins=x["plus_bins"]) for x in historical]
        for q in (5,7):
            data.extend(json.loads(s) for s in (HERE/f"arithmetic-{q}.jsonl").read_text().splitlines())
        for row in data:
            q,r,g=(row[k] for k in ("q","r","g"))
            bb=(L*q)()
            lib.bins(q,r,pow(g,-1,r),inv,edge,bb)
            bins=list(bb)
            moments=[sum(comb((-i)%q,k)*v for i,v in enumerate(bins))%q for k in range(3)]
            assert sum(bins)==0 and moments[:2]==[0,0]
            if "prior_bins" in row:
                assert bins==row["prior_bins"]
            out=dict(q=q,r=r,g=g,bins=bins,h=moments[2])
            if "w" in row:
                out["w"]=row["w"]
                if row["w"]:
                    out["unit"]=moments[2]*pow(row["w"],-2,q)%q
            result.append(out)
        receipt=dict(model=[1,-1,0,94,9],period="positive Neron component (one component)",
                     symbol="paired 2 Re/Omega; each sign pair counted once",
                     python=platform.python_version(),compiler=cc,**stats,rows=result)
        (HERE/"moments.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for verification")
    main()
