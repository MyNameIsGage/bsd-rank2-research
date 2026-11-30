"""Compute complete signed Manin-symbol bins by a forward OpenCL recurrence.

This optional accelerator produces the same JSON schema as moment_search.py.
The other GPU kernel derives its matrix rows from reversed Euclidean
remainders and retains three exact weighted sums. This one tracks forward
convergent denominators and retains a separate integer sum for every bin.
"""
import argparse
from array import array
import ctypes as C
import json
from math import comb
from pathlib import Path
import time

from gpu_moment import OpenCL, SIZE, UINT, ULONG, checked
from moment_search import HERE, factors, root_and_reflection, table_edges


def forward_bins(cl, edges, q, r, pilot=0):
    if not (3<q<=107 and factors(q)==[q] and r!=389 and (r-1)%(q*q)==0):
        raise ValueError("invalid prime or conductor")
    g,t=root_and_reflection(r)
    if not (r<2**48 and g<=1024):
        raise ValueError("outside proven kernel integer range")
    n=(r-1)//2
    first=(t+1)//2
    total=(n-(t%2))//2+1
    fixed=int(t%2==0)+int((n-t)%2==0)
    assert 2*(2*total-fixed)==r-1
    end=min(total,pilot) if pilot else total
    lanes, batch=32768,128
    # Align all starting exponents modulo q so a wave writes adjacent words.
    stride=((end+lanes*q-1)//(lanes*q))*q
    a,step=pow(g,first,r),pow(g,stride,r)
    seeds=array("Q")
    for _ in range(lanes):
        seeds.append(a)
        a=a*step%r
    seed_buffer=cl.buffer(seeds.tobytes())
    bin_bytes=8*q*lanes
    bin_buffer=cl.buffer(bytes(bin_bytes))
    clock=time.monotonic()
    try:
        for batch_index,offset in enumerate(range(0,stride,batch)):
            cl.arguments([ULONG(r),UINT(q),UINT(g),ULONG(t),ULONG(first),ULONG(end),
                          ULONG(stride),ULONG(offset),UINT(min(batch,stride-offset)),
                          seed_buffer,edges,bin_buffer])
            checked(cl.enqueue(cl.queue,cl.kernel,1,None,C.byref(SIZE(lanes)),
                               C.byref(SIZE(64)),0,None,None))
            if batch_index%32==31:
                checked(cl.finish(cl.queue))
        host=array("q",[0])*(q*lanes)
        data=(C.c_int64*(q*lanes)).from_buffer(host)
        checked(cl.read(cl.queue,bin_buffer,1,0,bin_bytes,data,0,None,None))
        bins=[sum(host[j*lanes:(j+1)*lanes]) for j in range(q)]
    finally:
        checked(cl.release(bin_buffer))
        checked(cl.release(seed_buffer))
    print(f"q={q} r={r} g={g} {end:,}/{total:,} orbits in "
          f"{time.monotonic()-clock:.3f}s",flush=True)
    if end<total:
        return None
    moments=[sum(comb((-j)%q,k)*v for j,v in enumerate(bins))%q for k in range(3)]
    if sum(bins)!=0 or moments[:2]!=[0,0]:
        raise ArithmeticError("lower moments disagree")
    return {"q":q,"r":r,"g":g,"fricke_reflection":t,"fricke_orbits":total,
            "plus_bins":bins,"inverse_moments":moments}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pair",nargs=2,type=int,action="append",required=True)
    parser.add_argument("--out",type=Path)
    parser.add_argument("--verify",type=Path)
    parser.add_argument("--pilot",type=int,default=0)
    args=parser.parse_args()
    if not __debug__ or (args.pilot and (args.verify or args.out)):
        parser.error("enable assertions and run full enumerations to save or verify")
    expected={}
    if args.verify:
        expected={(row["q"],row["r"]):row for row in json.loads(args.verify.read_bytes())}
    cl=OpenCL(HERE/"moment_bins.cl")
    edges=cl.buffer(bytes(table_edges()),readonly=True)
    stored=json.loads(args.out.read_bytes()) if args.out and args.out.exists() else []
    try:
        for q,r in args.pair:
            result=forward_bins(cl,edges,q,r,args.pilot)
            if result is None:
                continue
            if args.verify and result!=expected.get((q,r)):
                raise ArithmeticError(f"bin receipt mismatch at q={q} r={r}")
            print(f"Exact moments {result['inverse_moments']}",flush=True)
            if args.out:
                stored=[row for row in stored if (row["q"],row["r"])!=(q,r)]
                stored.append(result)
                tmp=args.out.with_suffix(".tmp")
                tmp.write_text(json.dumps(sorted(stored,key=lambda row:(row["q"],row["r"])),
                                          indent=2)+"\n",encoding="utf8")
                tmp.replace(args.out)
    finally:
        checked(cl.release(edges))


if __name__=="__main__":
    main()
