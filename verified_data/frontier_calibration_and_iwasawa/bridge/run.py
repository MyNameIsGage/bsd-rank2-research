"""Regenerate individual horizontal and vertical receipts with bounded subprocesses."""
import argparse
import ctypes as C
from concurrent.futures import ThreadPoolExecutor
import json
from math import comb, gcd
import os
from pathlib import Path
import struct
import subprocess
import sys
import time
import zlib

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
sys.path.insert(0, str(DATA / "prime16231"))
from finite_layer import compile_native

PAIRS = {5:(41,61), 7:(113,673), 11:(397,991), 13:(131,911), 17:(1667,5237),
         19:(2243,3877), 23:(1289,3727), 29:(12007,18329), 31:(2791,9859),
         37:(15541,17539), 41:(11399,16319)}
MODELS = {389:([0,1,1,-2,0],[[0,0],[1,0]]), 433:([1,0,0,0,1],[[0,1],[-1,1]])}
DEADLINE = 80
U32, I64, I8 = C.c_uint32, C.c_int64, C.c_int8
P8, PU32, P64 = C.POINTER(I8), C.POINTER(U32), C.POINTER(I64)

def store(name, result):
    (HERE/name).write_text(json.dumps(result, separators=(",", ":"))+"\n", encoding="utf8")

def pari(name, expression, gp, source=None):
    if source is None:
        source=(HERE/(name+".gp")).read_text(encoding="utf8")
    program=source+"\niferr("+expression+',e,print("FAIL ",e);quit(1));quit(0)\n'
    result=subprocess.run([gp,"-fq","-s","300M"],input=program,text=True,capture_output=True,timeout=DEADLINE,check=True)
    if result.stderr:
        raise RuntimeError(result.stderr)
    fields={}
    for line in result.stdout.splitlines():
        key, value=line.split(" ",1)
        if key in fields:
            raise ValueError("Repeated GP label: "+key)
        fields[key]=json.loads(value)
    return fields

def libraries():
    cache=HERE/"cache"
    cache.mkdir(exist_ok=True)
    path=cache/("layer.dll" if os.name=="nt" else "layer.so")
    if not path.exists() or path.stat().st_mtime < (HERE/"sums.c").stat().st_mtime:
        compile_native(cache,str(HERE/"sums.c"))
    lib=C.CDLL(str(path))
    lib.path_symbol.argtypes=[P8,U32,U32,U32]
    lib.path_symbol.restype=C.c_int
    lib.mixed.argtypes=[P8,U32,U32,U32,U32,C.POINTER(C.c_uint8),C.POINTER(C.c_uint8),U32,U32,P64]
    lib.mixed.restype=C.c_uint64
    lib.layer.argtypes=[P8,U32,C.c_int,U32,U32,PU32,PU32,P64,P64,P64]
    lib.layer.restype=C.c_uint64
    return lib

def edges(level, table):
    assert all(-128<=v<128 for v in table)
    if level==1141:
        assert len(table)==8*164
        def indices(p):
            inverse=[0]+[pow(c,-1,p) for c in range(1,p)]
            return [[d*inverse[c]%p if c else p for c in range(p)] for d in range(p)]
        small, large=indices(7),indices(163)
        return (I8*(level**2))(*[table[small[d%7][c%7]+8*large[d%163][c%163]]
                                for d in range(level) for c in range(level)])
    assert len(table)==level+1
    assert all(table[t]==table[-t%level] for t in range(level))
    inv=[0]+[pow(t,-1,level) for t in range(1,level)]
    return (I8*(level**2))(*[table[d*inv[c]%level] if c else table[level]
                              for d in range(level) for c in range(level)])

def logarithms(l, root, q):
    logs=(C.c_uint8*l)()
    x=1
    for i in range(l-1):
        logs[x]=i%q
        x=x*root%l
        assert (x==1)==(i==l-2)
    return logs

def horizontal(geom,level,q):
    rows=geom["rows"]
    l,m=(r[0] for r in rows)
    n=l*m
    assert n<2**32
    lib=libraries()
    edge=edges(level,geom["edges"])
    for a,value in geom["cusps"]:
        assert gcd(a,n)==1 and lib.path_symbol(edge,level,a,n)==value
    logs=[logarithms(r[0],r[2],q) for r in rows]
    end=(n+1)//2
    bounds=[(i,min(i+5000000,end)) for i in range(1,end,5000000)]
    def chunk(bound):
        first,stop=bound
        bins=(I64*(q*q))()
        units=lib.mixed(edge,level,l,m,q,*logs,first,stop,bins)
        multiples=lambda z:(stop-1)//z-(first-1)//z
        assert units==2*(stop-first-multiples(l)-multiples(m))
        return units,list(bins)
    hist=[0]*(q*q)
    count=0
    with ThreadPoolExecutor(max_workers=6) as workers:
        for size, partial in workers.map(chunk,bounds):
            count+=size
            hist=[a+b for a,b in zip(hist,partial)]
    assert count==(l-1)*(m-1)
    a,b=rows
    det=(a[3]*b[4]-a[4]*b[3])%q
    D=a[5]*b[5]*det**2%q
    numerator=sum((i//q)*(i%q)*v for i,v in enumerate(hist))
    period=geom["invariants"][-1]
    den=period*geom["den"]
    digit=numerator*pow(den,-1,q)%q
    kappa=digit*pow(D,-1,q)%q if gcd(D,q)==1 else None
    return dict(pair=[l,m],horizontal_histogram=hist,horizontal_count=count,
                window_count=len(bounds),full_symbol_numerator=numerator,full_symbol_denominator=den,
                full_digit=digit,determinant=det,weighted_square=D,kappa=kappa)

def run_prime(level, q, gp):
    model,basis=MODELS[level]
    pair=PAIRS[q] if level==389 else []
    args="ellinit("+json.dumps(model)+"),"+json.dumps(basis)+","+str(q)
    start=time.monotonic()
    geom=pari("geometry","geometry("+args+","+str(level)+","+json.dumps(pair)+")",gp)
    vert=pari("vertical","vertical("+args+")",gp)
    result=horizontal(geom,level,q)
    l,m=result["pair"]
    det=result["determinant"]
    D=result["weighted_square"]
    digit=result["full_digit"]
    kappa=result["kappa"]
    a_q,alpha,epsilon=vert["ordinary"]
    h1,h2=vert["height"]
    assert h1==h2
    R=h1[1]
    c2=vert["depth3"][1][2]
    assert c2%q==vert["depth2"][1][2]
    c_over = c2*pow(epsilon*R,-1,q*q)%(q*q) if R%q and epsilon%q else None
    record=dict(q=q,level=level,geometry=geom,vertical=vert,**result,
                cyclotomic_unit_quotient_mod_q2=c_over,seconds=round(time.monotonic()-start,3))
    store(f"row-{level}-{q}.json",record)
    print(level,q,[l,m],det,D,digit,kappa,vert["depth2"][1],c2,R,epsilon,c_over,flush=True)

def irregular():
    q=16231
    old=json.loads((DATA/"prime16231/finite_layer.json").read_bytes())
    tab=json.loads((DATA/"prime16231/manin_table.json").read_bytes())
    lib=libraries()
    edge=edges(389,tab["numerators"])
    initial=(U32*q)()
    steps=(U32*q)()
    for t in range(1,(q+1)//2):
        initial[t]=(-(pow(t,q-1,q*q)-1)//q)%q
        steps[t]=pow(t,-1,q)
    def block(b):
        start,stop=b
        bins=(I64*q)()
        parent=I64()
        bad=I64()
        count=lib.layer(edge,q,128,start,stop,initial,steps,bins,C.byref(parent),C.byref(bad))
        assert not bad.value and count==2*q*(stop-start)
        return list(bins),parent.value,count
    stop=(q+1)//2
    ranges=[(i,min(i+350,stop)) for i in range(1,stop,350)]
    hist=[0]*q
    parent=count=0
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=7) as pool:
        for partial,s,size in pool.map(block,ranges):
            hist=[a+b for a,b in zip(hist,partial)]
            parent+=s
            count+=size
    assert parent==0 and count==q*(q-1)
    assert hist==old["component_period_unstabilized_sums_by_j"]
    J=(-(pow(389,q-1,q*q)-1)//q)%q
    assert all(v==hist[(-J-j)%q] for j,v in enumerate(hist))
    coeff=[sum(v*comb(j,k) for j,v in enumerate(hist))*pow(2*128**2,-1,q)%q for k in range(9)]
    assert coeff==old["coefficients_mod_p"]
    payload=struct.pack("<"+"i"*q,*hist)
    (HERE/"irregular-bins.i32le.zlib").write_bytes(zlib.compress(payload,9))
    r=dict(q=q,trace=128,full_unit_disks=count,degree_zero_through_eight=coeff,fricke_shift=J,
           parent_mass=parent,individual_parent_hecke_checks=stop-1,reflection_checks=q,
           secondary_histogram_comparisons=q,parent_windows=ranges,seconds=round(time.monotonic()-start,3))
    store("irregular.json",r)
    print(r)

if __name__=="__main__":
    if not __debug__: raise SystemExit("Please enable Python assertions for this computation.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.environ.get("BSD_GP","gp"))
    parser.add_argument("--irregular",action="store_true")
    parser.add_argument("--level",type=int,default=389,choices=[389,433])
    parser.add_argument("--q",type=int,nargs="*")
    parser.add_argument("--worker",action="store_true",help=argparse.SUPPRESS)
    args=parser.parse_args()
    if args.worker:
        if args.irregular: irregular()
        else: run_prime(args.level,args.q[0],args.gp)
    elif args.irregular:
        subprocess.run([sys.executable,"-B",__file__,"--worker","--irregular"],timeout=DEADLINE,check=True)
    else:
        for q in args.q or (PAIRS if args.level==389 else [13]):
            subprocess.run([sys.executable,"-B",__file__,"--worker","--level",str(args.level),"--q",str(q),"--gp",args.gp],timeout=DEADLINE,check=True)
