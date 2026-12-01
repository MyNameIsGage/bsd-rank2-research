"""One independent subprocess per numerator window, with a parent-enforced timeout."""
import ctypes as C
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parent
P8 = C.POINTER(C.c_uint8)
PI8 = C.POINTER(C.c_int8)
U32 = C.c_uint32
PI64 = C.POINTER(C.c_int64)


def library(directory):
    edge = (C.c_int8*(389**2)).from_buffer_copy((directory/"edges.bin").read_bytes())
    dll = C.CDLL(str(directory/("layer.dll" if sys.platform=="win32" else "layer.so")))
    dll.symbol.argtypes = [PI8, U32, U32]
    dll.symbol.restype = C.c_int
    dll.accumulate.argtypes = [PI8,U32,U32,U32,U32,P8,P8,U32,U32,PI64]
    dll.accumulate.restype = C.c_uint64
    return edge,dll


def run(q,l,m,start,end,cache):
    began=time.monotonic()
    n=l*m
    if not (1<=start<end<=(n-1)//2+1 and n<2**32):
        raise ValueError("invalid arithmetic range")
    edge,lib=library(cache)
    left=(C.c_uint8*l).from_buffer_copy((cache/f"log-{q}-{l}.bin").read_bytes())
    right=(C.c_uint8*m).from_buffer_copy((cache/f"log-{q}-{m}.bin").read_bytes())
    bins=(C.c_int64*(q*q))()
    units=lib.accumulate(edge,n,q,l,m,left,right,start,end,bins)
    return dict(units=units,bins=list(bins),kernel_seconds=round(time.monotonic()-began,3))


if __name__=="__main__":
    q,l,m,start,end=map(int,sys.argv[1:6])
    print(json.dumps(run(q,l,m,start,end,Path(sys.argv[6])),separators=(",",":")))
