"""Integrate the degree-five ray quotients at one witness/control or two controls."""
import argparse
from array import array
import ctypes
import json
from math import comb
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
SWEEP = HERE.parents[1] / "mt_sweep"
sys.path.insert(0,str(SWEEP))
from gpu_moment import OpenCL, UINT, ULONG, SIZE, checked, table as inverse_table
from moment_search import table_edges

Q = 5


def logs(r, g):
    out = bytearray([255])*r
    x = 1
    for k in range(r-1):
        assert out[x]==255
        out[x]=k%Q
        x=x*g%r
    assert x==1 and out[0]==255 and out.count(255)==1
    return out


def integrate(forward, log_r, log_s):
    r, s = len(log_r), len(log_s)
    name = "moment_bins.cl" if forward else "gpu_moment.cl"
    header = (SWEEP/name).read_text(encoding="utf8").split("__kernel void moments",1)[0]
    src = (("#define FORWARD\n" if forward else "") + header
           + (HERE/"joint.cl").read_text(encoding="ascii"))
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/"joint.cl"
        path.write_text(src,encoding="utf8")
        cl=OpenCL(path)
    lanes=32768
    half=(r*s-1)//2
    words=26*lanes
    # Each lane handles at most ceil(half/lanes) paths. Each doubled symbol
    # is bounded by 8*bit_length(R*S) since |edge|<=2 and the Euclidean step count is bounded by twice the bit length.
    assert ((half+lanes-1)//lanes)*8*(r*s).bit_length()<2**31
    lr=cl.buffer(bytes(log_r),readonly=True)
    ls=cl.buffer(bytes(log_s),readonly=True)
    edges=cl.buffer(bytes(table_edges()) if forward else inverse_table(),readonly=True)
    out=cl.buffer(bytes(4*words))
    try:
        for lo in range(1, half+1, lanes*128):
            stop=min(half+1,lo+lanes*128)
            cl.arguments([ULONG(lo),ULONG(stop),UINT(r),UINT(s),lr,ls,edges,out])
            checked(cl.enqueue(cl.queue,cl.kernel,1,None,ctypes.byref(SIZE(lanes)),
                               ctypes.byref(SIZE(64)),0,None,None))
        vals=array("i",[0])*words
        dest=(ctypes.c_int32*words).from_buffer(vals)
        checked(cl.read(cl.queue,out,1,0,4*words,dest,0,None,None))
    finally:
        for buf in (lr,ls,edges,out):
            checked(cl.release(buf))
    totals=[sum(vals[k*lanes:(k+1)*lanes]) for k in range(26)]
    assert totals.pop()==(r-1)*(s-1)
    return [totals[k:k+Q] for k in range(0,25,Q)]


def binomial_transform(bins):
    return [[sum(comb(i,a)*comb(j,b)*bins[i][j] for i in range(a,Q) for j in range(b,Q))%Q
             for b in range(Q)] for a in range(Q)]


def axis(row, other, shift, marginal, quartic):
    bins=[row["bins"][-j%Q] for j in range(Q)]
    expected=[other["trace"]*bins[j]-bins[(j-shift)%Q]-bins[(j+shift)%Q] for j in range(Q)]
    assert marginal==expected
    h=sum(comb(j,2)*v for j,v in enumerate(bins))%Q
    assert quartic==(-shift*shift*h)%Q
    return dict(modulus=row["r"],other=other["r"],other_trace=other["trace"],
                log_other=shift,bins=bins,marginal=marginal,h=h,quartic=quartic)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--integrate",action="store_true",help="recompute all bins in both directions")
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--zero-control",action="store_true",help="use 577901 and 13001, both with h=w=0")
    args=parser.parse_args()
    if not __debug__ or (args.write and not args.integrate):
        parser.error("enable assertions and run both integrations to write receipts")
    R, S = (577901 if args.zero_control else 116201), 13001
    path=HERE/("joint_zero.json" if args.zero_control else "joint.json")
    scans=json.loads((HERE/"split_bins.json").read_bytes())["scans"]
    first={row["r"]:row for row in scans[0]["rows"]}
    r,s=first[R],first[S]
    lr,ls=logs(R,r["g"]),logs(S,s["g"])
    if args.integrate:
        bins=integrate(False,lr,ls)
        assert bins==integrate(True,lr,ls)
    else:
        bins=json.loads(path.read_bytes())["bins"]
    coeff=binomial_transform(bins)
    r_axis=axis(r,s,lr[S%R],list(map(sum,bins)),coeff[4][0])
    s_axis=axis(s,r,ls[R%S],list(map(sum,zip(*bins))),coeff[0][4])
    nonzero=[(a+b,a,b,coeff[a][b]) for a in range(Q) for b in range(Q) if coeff[a][b]]
    assert nonzero
    minimum=min(t[0] for t in nonzero)
    receipt=dict(q=Q,r=R,s=S,level=R*S,unit_numerators=(R-1)*(S-1),bin_order="negative logarithms",
                 bins=bins,binomial_coefficients_mod_q=coeff,r_axis=r_axis,s_axis=s_axis,
                 least_total_degree=minimum,
                 leading_terms=[[a,b,c] for d,a,b,c in nonzero if d==minimum])
    if args.write:
        path.write_text(json.dumps(receipt,indent=2)+"\n",encoding="ascii")
    else:
        assert receipt==json.loads(path.read_bytes())
    print(json.dumps({k:receipt[k] for k in ("unit_numerators","least_total_degree","leading_terms")}))
    print("quartic axes and shifts",r_axis["quartic"],r_axis["log_other"],s_axis["quartic"],s_axis["log_other"])


if __name__=="__main__":
    main()
