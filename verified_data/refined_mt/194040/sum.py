"""Sum the certified edges in all multiplicative bins. No proposed unit enters the sum."""
import argparse
import ctypes as C
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from math import comb,isqrt
from pathlib import Path
import sys
import tempfile
import zlib

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"prime16231"))
from finite_layer import compile_native
N=194040


def lookup():
    lut=[]
    for p,m in [(2,8),(3,9),(5,5),(7,49),(11,11)]:
        for x in range(m):
            for y in range(m):
                lut.append(y*pow(x,-1,m)%m if x%p else
                           m+(x*pow(y,-1,m)%m)//p if y%p else 255)
    return bytes(lut)


def reflection(g,r):
    n=(r-1)//2
    m=isqrt(n)+1
    b=pow(g,2,r)
    baby={pow(b,j,r):j for j in range(m)}
    t=pow(N,-2,r)
    step=pow(b,-m,r)
    for i in range(m+1):
        if t in baby: return (i*m+baby[t])%n
        t=t*step%r
    raise ArithmeticError("Fricke reflection")


def run(path,output,workers):
    raw=zlib.decompress(path.read_bytes()) if path.suffix==".zlib" else path.read_bytes()
    assert len(raw)==580608*2 and sys.byteorder=='little'
    edges=(C.c_int16*580608).from_buffer_copy(raw)
    lut=lookup()
    L=(C.c_uint8*len(lut)).from_buffer_copy(lut)
    rows=[]
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as build:
        lib,_,compiler=compile_native(build,str(HERE/"bins.c"))
        api=C.CDLL(str(lib))
        u=C.c_uint32
        common=[C.POINTER(C.c_uint8),C.POINTER(C.c_int16)]
        api.bins.argtypes=common+[u]*8+[C.POINTER(C.c_int64)]
        api.bins.restype=None
        api.twice_symbol.argtypes=common+[u,u]
        api.twice_symbol.restype=C.c_int
        controls={}
        for r in (13,17,19):
            controls[str(r)]=[api.twice_symbol(L,edges,a,r) for a in range(1,r)]
        for line in (HERE/"primes.jsonl").read_text(encoding="ascii").splitlines():
            row=json.loads(line)
            q,r,g=row["q"],row["r"],row["g"]
            t=reflection(g,r)
            assert pow(g,2*t,r)*N*N%r==1
            n=(r-1)//2
            first=(t+1)//2
            total=(n-(t%2))//2+1
            assert 2*(2*total-int(t%2==0)-int((n-t)%2==0))==r-1
            def piece(i):
                lo=i*total//workers
                hi=(i+1)*total//workers
                vals=(C.c_int64*q)()
                api.bins(L,edges,r,q,g,pow(g,first+lo,r),lo,hi,first,t,vals)
                return list(vals)
            with ThreadPoolExecutor(max_workers=workers) as pool:
                bins=list(map(sum,zip(*pool.map(piece,range(workers)))))
            digits=[sum(v*comb((-j)%q,k) for j,v in enumerate(bins))%q for k in range(3)]
            assert sum(bins)==0 and digits[:2]==[0,0],(r,bins,digits)
            rows.append(dict(q=q,r=r,g=g,fricke_reflection=t,orbits=total,bins=bins,
                             moments=digits,w=row['w'],ratio=digits[2]*pow(row['w'],-2,q)%q if row['w'] else None))
    output.write_text(json.dumps(dict(compiler=compiler,edge_sha256=hashlib.sha256(raw).hexdigest(),
        control_twice_symbols=controls,rows=rows),indent=2)+"\n",encoding="ascii")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--edges",type=Path,required=True)
    p.add_argument("--output",type=Path,default=HERE/"bins.json")
    p.add_argument("--workers",type=int,default=3)
    a=p.parse_args()
    assert __debug__ and 1<=a.workers<=64
    run(a.edges,a.output,a.workers)
