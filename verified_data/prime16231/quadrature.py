"""Compute the normalized analytic [T²] modulo p² with a tame Hecke transform.

The cache is built with build_rows.py, independently of heights and of the
conjectural BSD order. --pilot bounds the number of evaluated half-classes.
"""
from array import array
import argparse
import concurrent.futures
import ctypes
import hashlib
import json
from pathlib import Path
import platform
import struct
import sys
import tempfile
import time

from finite_layer import HERE, I8, I32, compile_native


def symbol(a, b, table, inverses):
    n, d = a, b
    prev, older, sign, value = 0, 1, 1, 0
    while d:
        q, r = divmod(n, d)
        current = q*prev + older
        row = current * sign * inverses[prev % 389] % 389 if prev % 389 else 389
        value += table[row]
        n,d,prev,older,sign = d,r,current,prev,-sign
    return value


def run(p, workers, cache, dest, pilot):
    if p not in (5,11,23,101,16231) or not 1 <= workers <= 32:
        raise ValueError("unsupported prime or worker count")
    data = json.loads((HERE/"manin_table.json").read_bytes())
    table = data["numerators"]
    assert data["common_denominator"] == 1 and data["model"] == [0,1,1,-2,0]
    Q = p*p
    ap = -sum(0 if not (y:=(1+4*(x**3+x*x-2*x))%p) else
              (1 if pow(y,(p-1)//2,p)==1 else -1) for x in range(p))
    if ap % p == 0:
        raise ValueError("requires good ordinary reduction")
    alpha = (ap-p*pow(ap,-1,Q))%Q
    assert (alpha**2-ap*alpha+p)%Q == 0
    raw = cache.read_bytes()
    assert sys.byteorder == "little" and struct.unpack("<8sIII", raw[:20]) == (b"BSDROWS1",p,389,390)
    assert len(raw) == 20+390*(3+2*p)*2
    uint16 = ctypes.c_uint16
    rows = (uint16*((len(raw)-20)//2)).from_buffer_copy(raw,20)
    inv = (I32*p)(0,*[pow(i,-1,p) for i in range(1,p)])
    inv_n = (I32*389)(0,*[pow(i,-1,389) for i in range(1,389)])
    values = (I8*390)(*table)
    omega = [pow(a,Q,p**3) for a in range(p)]
    t1 = (I32*p)(*[(t//p)%p for t in omega])
    t2 = (I32*p)(*[t//Q for t in omega])
    parent = (I32*p)(*[symbol(a,p,table,inv_n) for a in range(p)])
    end = (Q-1)//2+1
    if pilot:
        end = min(end,1+pilot)
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as directory:
        path, cmd, compiler = compile_native(directory,"quadrature.c")
        native = ctypes.CDLL(str(path))
        ptr=ctypes.POINTER(I32)
        common=[ptr,ptr,ctypes.POINTER(I8),ctypes.POINTER(uint16)]
        native.branch.argtypes=[I32,I32,*common,ptr]
        native.branch.restype=None
        native.block.argtypes=[I32,I32,I32,*common,ptr,ptr,ptr,I32,ptr]
        native.block.restype=None
        common_args=[inv,inv_n,values,rows]
        if p == 16231:
            for b,expected in zip([1,16232,1234567,Q//2,Q-1],[11941,7661,9395,11941,4161]):
                branch=(I32*2)()
                native.branch(b,p,*common_args,branch)
                assert list(branch)==[symbol(b,Q,table,inv_n),expected], (b,list(branch),expected)
        # Test the digit polynomial against a separate Fermat-quotient formula.
        for b in {1,p+1,Q//2,Q-1,*(i*(Q//131)+1 for i in range(130))}:
            a=b%p
            if not a: continue
            k=b//p
            j=((k-t1[a])*inv[a])%p
            carry=(t1[a]+a*j-k)//p
            h=(-(t2[a]+t1[a]*j+a*j*(j-1)//2+carry)*inv[a])%p
            w=(pow(b,p-1,p**3)-1)//p
            fermat=(w-p*w*w*pow(2,-1,Q))*pow((p-1)*(1-p*pow(2,-1,Q)),-1,Q)%Q
            assert j+p*h == fermat
        pieces=min(max(32,workers*4),end-1)
        def calculate(i):
            first=1+(end-1)*i//pieces
            last=1+(end-1)*(i+1)//pieces
            out=(I32*3)()
            native.block(first,last,p,*common_args,t1,t2,parent,pow(alpha,-1,Q),out)
            return [first,last,*list(out)]
        start=time.perf_counter()
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            parts=list(pool.map(calculate,range(pieces)))
        elapsed=time.perf_counter()-start
    coarse=sum(r[2] for r in parts)%Q
    correction=sum(r[3] for r in parts)%p
    result=(coarse+p*correction)%Q
    assert result==sum(r[4] for r in parts)%Q
    reference={5:24,11:42,23:511}
    if not pilot and p in reference:
        assert result==reference[p], (p,result,reference[p])
    record=dict(p=p,model=data["model"],alpha_mod_p2=alpha,
        component_to_full_period=2,generator=1+p,branch="trivial",precision_modulus=Q,
        full=not pilot, half_range_end_exclusive=end,workers=workers, pieces=parts,
        coarse=coarse,correction_mod_p=correction,weighted_sum_mod_p2=result,
        elapsed_seconds=elapsed,cache_sha256=hashlib.sha256(raw).hexdigest(),
        python=platform.python_version(),compiler=compiler,compile_command=cmd)
    dest.write_text(json.dumps(record,indent=2)+"\n",encoding="utf8")
    print({k:v for k,v in record.items() if k not in ("pieces","compile_command")},flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p",type=int)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--cache",type=Path)
    parser.add_argument("--pilot",type=int,default=0)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    run(args.p,args.workers,args.cache or HERE/f"rows_{args.p}.bin",args.output,args.pilot)
