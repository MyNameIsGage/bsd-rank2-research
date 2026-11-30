"""Compute degree-q, Sylow, even and full integer lifts on all archived sweep conductors."""
import argparse
from array import array
import ctypes as C
import json
from pathlib import Path
import platform
import sys
import tempfile
import time

from lifts import HERE, DATA, SWEEP, compute, read_receipts, require

sys.path.insert(0,str(SWEEP))
from gpu_moment import OpenCL, SIZE, UINT, ULONG, checked, table

LANES, BATCH = 32768,128


def signed(z,bits):
    return z-(1<<bits) if z >> (bits-1) else z


def run_pair(cl, edges, q, r, g, t, max_edge):
    start_time=time.monotonic()
    n=(r-1)//2
    require(r<2**39 and pow(g,t,r) in {389,(-389)%r} and 0<=t<n,"Fricke inputs")
    first, end = (t+1)//2, (t+n)//2+1
    fixed=int(t%2==0)+int((t+n)%2==0)
    require(2*(2*(end-first)-fixed)==r-1,"orbit partition")
    stride=(end-first+LANES-1)//LANES
    d=1
    while n%(q*d)==0:
        d*=q
    sym_bound=2*r.bit_length()*max_edge
    m=2*sym_bound
    I1=BATCH*(BATCH-1)//2
    I2=BATCH*(BATCH-1)*(2*BATCH-1)//6
    require(d<=11449 and g<=1024,"kernel bounds")
    require(m*I2<2**31 and 4*n*m*I1+2*m*I2<2**63,"affine tile bounds")
    require(2*n*m*BATCH+2*m*I1<2**63,"linear tile bound")
    require(stride*2*m*(d-1)*(d-2)//2<2**63,"projected lane range")
    require((r-1)*sym_bound*n*n<2**127,"wide square bound")
    seeds=array("Q")
    a,step=pow(g,first,r),pow(g,stride,r)
    for _ in range(LANES):
        seeds.append(a)
        a=a*step%r
    seed_buf=cl.buffer(seeds.tobytes())
    word_bytes=LANES*7*8
    total_buf=cl.buffer(bytes(word_bytes))
    try:
        for i,offset in enumerate(range(0,stride,BATCH)):
            cl.arguments([ULONG(r),UINT(q),UINT(d),UINT(g),ULONG(t),ULONG(first),ULONG(end),
                          ULONG(stride),ULONG(offset),UINT(min(BATCH,stride-offset)),seed_buf,
                          edges,total_buf])
            checked(cl.enqueue(cl.queue,cl.kernel,1,None,C.byref(SIZE(LANES)),
                               C.byref(SIZE(64)),0,None,None))
            if i%32==31:
                checked(cl.finish(cl.queue))
        words=array("Q",[0])*(7*LANES)
        buffer=(C.c_uint64*len(words)).from_buffer(words)
        checked(cl.read(cl.queue,total_buf,1,0,word_bytes,buffer,0,None,None))
    finally:
        checked(cl.release(seed_buf))
        checked(cl.release(total_buf))
    linear=square=projected=primary=zero=0
    for i in range(0,len(words),7):
        linear+=signed(words[i]|(words[i+1]<<64),128)
        square+=signed(words[i+2]|(words[i+3]<<64),128)
        projected+=signed(words[i+4],64)
        primary+=signed(words[i+5],64)
        zero+=signed(words[i+6],64)
    require(zero==0 and (square-linear)%2==0 and linear%2==0,"parity or constant")
    even=(square-linear)//2
    full=even+n*linear//2
    require(full%q==even%q==primary%q==projected%q,"projection compatibilities")
    return dict(q=q,r=r,g=g,sylow_order=d,orbits=end-first,projected_quadratic=projected,
                sylow_quadratic=primary,even_linear=linear,even_quadratic=even,
                full_quadratic=full,device=cl.name,python=platform.python_version(),
                seconds=round(time.monotonic()-start_time,3))


def controls():
    archived={}
    for f in sorted((DATA/"refined_mt"/"389").glob("moments-*.jsonl")):
        for line in f.read_text().splitlines():
            row=json.loads(line)
            archived[row["q"],row["r"],row["g"]]=row
    return archived


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-q",default=107,type=int)
    parser.add_argument("--resume",action="store_true",help="keep completed/checkable rows")
    parser.add_argument("--out",type=Path,default=HERE/"full.jsonl")
    args=parser.parse_args()
    projected={(r["q"],r["r"]):r["quadratic_lift"] for r in compute()}
    _,_,_,inverse=read_receipts()
    archived=controls()
    receipts={}
    if args.resume and args.out.exists():
        for line in args.out.read_text().splitlines():
            row=json.loads(line)
            receipts[row["q"],row["r"]]=row
    max_edge=max(map(abs,json.loads((DATA/"prime16231"/"manin_table.json").read_bytes())["numerators"]))
    helper=(SWEEP/"gpu_moment.cl").read_text(encoding="utf-8").split("__kernel void moments",1)[0]
    with tempfile.TemporaryDirectory() as build:
        combined=Path(build)/"full.cl"
        combined.write_text(helper+(HERE/"full.cl").read_text(encoding="ascii"),encoding="utf-8")
        cl=OpenCL(combined)
    edges=cl.buffer(table(),readonly=True)
    try:
        for key,quadratic in projected.items():
            q,r=key
            if q>args.max_q:
                continue
            spec=inverse[key]
            row=receipts.get(key)
            if row is None:
                row=run_pair(cl,edges,q,r,spec["g"],spec["fricke_log"],max_edge)
            require(row["g"]==spec["g"] and row["orbits"]==spec["orbits"] and
                    row["projected_quadratic"]==quadratic,"full projected control")
            previous=archived.get((q,r,row["g"]))
            if previous is not None:
                for k in ("even_linear","even_quadratic","full_quadratic"):
                    require(row[k]==previous[k],f"independent integer control {key} {k}")
            receipts[key]=row
            args.out.with_suffix(".tmp").write_text("".join(json.dumps(receipts[k])+"\n"
                 for k in sorted(receipts)),encoding="ascii")
            args.out.with_suffix(".tmp").replace(args.out)
            print(f'q={q} r={r} full={row["full_quadratic"]} ({row["seconds"]}s)',flush=True)
    finally:
        checked(cl.release(edges))


if __name__=="__main__":
    main()
