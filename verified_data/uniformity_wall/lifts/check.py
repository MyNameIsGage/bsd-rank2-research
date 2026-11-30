"""Verify all full-order receipts and, optionally, compare GPU tiles to direct forward paths."""
import argparse
from array import array
import csv
import ctypes as C
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, localcontext
import importlib.util
import io
import json
from math import comb
from pathlib import Path
import statistics
import tempfile

from full import HERE, DATA, SWEEP, OpenCL, checked, table, SIZE, UINT, ULONG, signed, controls
from lifts import compute, read_receipts, require


def cpu29(row):
    """Recompute a full-order coefficient above 2^64 with the CPU sign-pair implementation."""
    source=DATA/"refined_mt"/"389"/"lifts.py"
    spec=importlib.util.spec_from_file_location("archived_cpu_lifts",source)
    old=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as build:
        dll,_,compiler=old.compile_native(build,str(source.with_suffix(".c")))
        library=C.CDLL(str(dll))
        cpu=library.lifts
        cpu.argtypes=[C.c_uint32]*6+[C.POINTER(C.c_int8),C.POINTER(C.c_int64),C.POINTER(C.c_uint64)]
        cpu.restype=C.c_uint32
        with ThreadPoolExecutor(max_workers=6) as pool:
            actual=old.compute(row,old.edge_table(),cpu,pool,6)
    for key in ("even_linear","even_quadratic","full_quadratic"):
        require(actual[key]==row[key],f"whole CPU control at 29, {key}")
    return {key:actual[key] for key in ("q","r","g","full_quadratic","even_linear","even_quadratic")}


def qpart(n,q):
    d=1
    while n%(d*q)==0:
        d*=q
    return d


def exact_tile(row, t, start, stop, symbols):
    """Forward continued fractions, with each sign and reflected exponent separately."""
    q,r,g=row["q"],row["r"],row["g"]
    n=(r-1)//2
    d=qpart(n,q)
    total=[0]*5
    inv=[0]+[pow(i,-1,389) for i in range(1,389)]
    def forward(a):
        x,y,old,cur=r,a,0,1
        result=symbols[-1]
        while y:
            quot,rem=divmod(x,y)
            following=old+quot*cur
            result+=symbols[(following*inv[cur%389])%389 if cur%389 else 389]
            x,y,old,cur=y,rem,cur,following
        return result
    for j in range(start,stop):
        opposite=(t-j)%n
        for e in {j,opposite}:
            for x in (e,e+n):
                value=forward(pow(g,-x,r))
                for i,weight in enumerate((e,e*e,comb(x%q,2),comb(x%d,2),1)):
                    total[i]+=value*weight
    return total


def compare_tiles(receipts):
    original=(SWEEP/"gpu_moment.cl").read_text(encoding="utf-8")
    helper=original.split("__kernel void moments",1)[0]
    with tempfile.TemporaryDirectory() as directory:
        kernel=Path(directory)/"window.cl"
        kernel.write_text(helper+(HERE/"full.cl").read_text(encoding="ascii"),encoding="utf-8")
        cl=OpenCL(kernel)
    edges=cl.buffer(table(),readonly=True)
    model=json.loads((DATA/"prime16231/manin_table.json").read_bytes())
    symbols=model["numerators"]
    _,_,_,inverse=read_receipts()
    count=wide_tiles=0
    try:
        for row in receipts:
            q,r,g=row["q"],row["r"],row["g"]
            t=inverse[q,r]["fricke_log"]
            n=(r-1)//2
            first,end=(t+1)//2,(t+n)//2+1
            for middle in {first,t,end-1,(first+end)//2}:
                start=max(first,middle-37)
                stop=min(end,start+97)
                # Lane zero is active. Other CL lanes start beyond stop.
                buf=cl.buffer(array("Q",[pow(g,start,r)]*64).tobytes())
                out=cl.buffer(bytes(64*7*8))
                vals=array("Q",[0])*(64*7)
                data=(C.c_uint64*len(vals)).from_buffer(vals)
                try:
                    cl.arguments([ULONG(r),UINT(q),UINT(row["sylow_order"]),UINT(g),ULONG(t),
                                  ULONG(start),ULONG(stop),ULONG(128),ULONG(0),UINT(stop-start),
                                  buf,edges,out])
                    checked(cl.enqueue(cl.queue,cl.kernel,1,None,C.byref(SIZE(64)),C.byref(SIZE(64)),
                                       0,None,None))
                    checked(cl.read(cl.queue,out,1,0,len(vals)*8,data,0,None,None))
                finally:
                    checked(cl.release(out))
                    checked(cl.release(buf))
                got=[signed(vals[0]|(vals[1]<<64),128),signed(vals[2]|(vals[3]<<64),128),
                     *(signed(z,64) for z in vals[4:7])]
                require(not any(vals[7:]),"inactive lane")
                require(got==exact_tile(row,t,start,stop,symbols),f"forward path tile {q=} {r=} {start=}")
                count+=1
                wide_tiles+=abs(got[1])>2**64
    finally:
        checked(cl.release(edges))
    return {"tile_count":count,"tile_square_sums_above_2_to_64":wide_tiles}


def summarize(rows):
    selected=[r for r in rows if r["projected_quadratic"]%r["q"]]
    out={}
    with localcontext() as ctx:
        ctx.prec=60
        for name in ("projected_quadratic","sylow_quadratic","even_quadratic","full_quadratic"):
            ratios={}
            for denominator in ("q","sqrt_r"):
                values=[Decimal(abs(row[name]))/(row["q"] if denominator=="q" else Decimal(row["r"]).sqrt())
                        for row in selected]
                ratios[denominator]={key:f"{fn(values):.10f}" for key,fn in
                                     (("min",min),("median",statistics.median),("max",max))}
            out[name]=ratios
    return out


def scaling_csv(rows):
    stream=io.StringIO(newline="")
    writer=csv.writer(stream,lineterminator="\n")
    writer.writerow(["q","r","projected_lift","sylow_lift","even_lift","full_lift",
                     "abs_full_over_q","abs_full_over_sqrt_r","abs_full_over_period_squared_sqrt_r"])
    with localcontext() as ctx:
        ctx.prec=60
        for row in rows:
            q,r=row["q"],row["r"]
            h=Decimal(abs(row["full_quadratic"]))
            root=Decimal(r).sqrt()
            writer.writerow([q,r,row["projected_quadratic"],row["sylow_quadratic"],row["even_quadratic"],
                             row["full_quadratic"],f"{h/q:.10f}",f"{h/root:.10f}",
                             f"{h/((r-1)**2*root):.10f}"])
    return stream.getvalue()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",type=Path,default=HERE/"full.jsonl",help="full-order receipt to verify")
    parser.add_argument("--tiles",action="store_true",help="recompute all independent forward-path controls")
    parser.add_argument("--cpu29",action="store_true",help="recompute the full >64-bit CPU control")
    parser.add_argument("--write",action="store_true",help="save the statistics and tile receipt")
    args=parser.parse_args()
    new=[json.loads(line) for line in args.full.read_text().splitlines()]
    indexed={(row["q"],row["r"]):row for row in new}
    bins=compute()
    require(len(indexed)==len(new)==len(bins),"full receipt coverage")
    archived=controls()
    overlapping=0
    for row in bins:
        q,r,g=row["q"],row["r"],row["g"]
        full=indexed[q,r]
        m=r-1
        n=m//2
        d=qpart(n,q)
        require(full["g"]==g and full["sylow_order"]==d and full["projected_quadratic"]==row["quadratic_lift"],
                "input or full degree-q check")
        require(full["even_quadratic"]%d==full["sylow_quadratic"]%d and
                full["full_quadratic"]%d==full["sylow_quadratic"]%d and
                full["full_quadratic"]%q==row["residue_mod_q"],"Sylow congruences")
        require(full["full_quadratic"]==full["even_quadratic"]+n*full["even_linear"]//2 and
                full["even_linear"]%2==0,"sign-pair sum")
        if (q,r,g) in archived:
            ref=archived[q,r,g]
            require(all(full[k]==ref[k] for k in ("full_quadratic","even_linear","even_quadratic")),
                    "independent full-integer control")
            overlapping+=1
    summary={"cases":len(new),"complete_full_integer_controls":overlapping,
             "sum_receipt_wall_seconds":round(sum(r["seconds"] for r in new),3),
             "per_row_timing_includes_seeding_kernel_and_host_read":"seconds",
             "witness_abs_lift_divided_by":summarize(new)}
    stored=HERE/"full_checks.json"
    scales=HERE/"full_scaling.csv"
    if args.tiles:
        summary.update(compare_tiles(new))
    if args.cpu29:
        summary["fresh_cpu_control"]=cpu29(indexed[29,564252131])
    if args.write:
        require(args.tiles and args.cpu29,"--write requires --tiles and --cpu29")
        stored.write_text(json.dumps(summary,indent=2)+"\n",encoding="ascii")
        scales.write_text(scaling_csv(new),encoding="ascii")
    else:
        saved=json.loads(stored.read_bytes())
        for key,val in summary.items():
            # Replay timings depend on device, host and system load.
            if key!="sum_receipt_wall_seconds":
                require(val==saved[key],f"{key} differs from archived summary")
        require(scales.read_text(encoding="ascii")==scaling_csv(new),"full scaling table")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
