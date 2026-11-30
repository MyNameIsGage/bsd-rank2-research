"""Exact all-unit tame Manin moments for a prime r listed by split_search.py.

The field and smallest split prime are certified separately by PARI. This
driver certifies a primitive root, Fricke-orbit coverage, and integral bins.
Run it from any directory with --q Q --r R, or --candidates FILE for a batch.
Use --output FILE for an atomic, resumable JSON receipt. With --verify FILE,
each requested row is freshly computed and compared with its recorded bins.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from ctypes import CDLL, POINTER, c_uint32, c_uint64, c_int8, c_int64
from hashlib import sha256
import json
from math import comb, isqrt
import os
from pathlib import Path
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
TABLE = HERE.parent / "prime16231/manin_table.json"
sys.path.insert(0, str(HERE.parent / "prime16231"))
from finite_layer import compile_native


def factors(n):
    divisors = []
    d = 2
    while d*d <= n:
        if n % d == 0:
            divisors.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        divisors.append(n)
    return divisors


def root_and_reflection(r):
    primes = factors(r-1)
    g = next(i for i in range(2, r) if all(pow(i, (r-1)//p, r) != 1 for p in primes))
    # The order r-1 also gives an elementary independent primality test.
    assert pow(g, r-1, r) == 1
    n = (r-1)//2
    width = isqrt(n)+1
    base = g*g % r
    target = pow(389, -2, r)
    baby = {}
    a = 1
    for j in range(width):
        baby[a] = j
        a = a*base % r
    step = pow(a, -1, r)
    for i in range(width+1):
        if target in baby:
            t = (i*width+baby[target]) % n
            assert pow(base, t, r)*389**2 % r == 1
            return g, t
        target = target*step % r
    raise ArithmeticError("no Fricke reflection exponent")


def table_edges():
    table = json.loads(TABLE.read_bytes())
    assert table["model"] == [0,1,1,-2,0] and table["plus_component_period"]
    assert table["common_denominator"] == 1 and table["level"] == 389
    values = table["numerators"]
    assert values[389] == 0 and all(values[i] == values[-i%389] for i in range(389))
    fingerprint = sha256(bytes(x+128 for x in values)).hexdigest()
    assert fingerprint == "c05245e234e24c2fd144b40d09c7fd3ce88d39a1319276f9202a70f11002ed71"
    inverse = [0] + [pow(i,-1,389) for i in range(1,389)]
    return (c_int8*(389**2))(*[values[d*inverse[c]%389] if c else values[389]
                              for c in range(389) for d in range(389)])


def run(q, r, workers, native, edges, pilot=0):
    assert 3 < q <= 107 and factors(q) == [q]
    assert r != 389 and (r-1)%(q*q) == 0
    g,t = root_and_reflection(r)
    assert r*g < 2**64 and 4*r*r.bit_length() < 2**63
    n = (r-1)//2
    start = (t+1)//2
    total = (n-(t%2))//2+1
    fixed = int(t%2==0) + int((n-t)%2==0)
    assert 2*(2*total-fixed) == r-1
    end = min(total,pilot) if pilot else total
    pieces = min(end,4*workers)
    def block(i):
        lo,hi = end*i//pieces,end*(i+1)//pieces
        bins = (c_int64*q)()
        native.accumulate(r,q,g,pow(g,start+lo,r),lo,hi,start,t,n,edges,bins)
        return list(bins)
    clock = time.perf_counter()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        bins = list(map(sum, zip(*pool.map(block,range(pieces)))))
    elapsed = time.perf_counter()-clock
    if end < total:
        print(f"Pilot: {end:,} of {total:,} orbits in {elapsed:.3f}s "
              f"({end/elapsed:,.0f} orbits/s)", flush=True)
        return None
    moments = [sum(comb((-j)%q,k)*value for j,value in enumerate(bins))%q
               for k in range(3)]
    assert sum(bins) == 0 and moments[0:2] == [0,0]
    print(f"q={q} r={r} g={g} h={moments[2]} orbits={total:,} "
          f"time={elapsed:.3f}s", flush=True)
    return {"q":q,"r":r,"g":g,"fricke_reflection":t,"fricke_orbits":total,
            "plus_bins":bins,"inverse_moments":moments}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q",type=int)
    parser.add_argument("--r",type=int)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--pilot",type=int,default=0)
    parser.add_argument("--candidates",type=Path)
    parser.add_argument("--max-r",type=int)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--verify",type=Path)
    args = parser.parse_args()
    if not __debug__ or not 1 <= args.workers <= 64:
        parser.error("assertions required and workers must be in 1..64")
    if args.candidates and not (args.r or args.q):
        rows = [(p["q"],hit["r"]) for p in json.loads(args.candidates.read_bytes()) for hit in p["hits"]]
    elif args.r and args.q and not args.candidates:
        rows = [(args.q,args.r)]
    else:
        parser.error("give --q and --r, or a PARI candidate file")
    if args.max_r:
        rows = [(q,r) for q,r in rows if r <= args.max_r]
    if args.verify and args.output:
        parser.error("--verify and --output must be used separately")
    if args.pilot and (args.output or args.verify):
        parser.error("a pilot cannot write a certificate")
    expected = {}
    if args.verify:
        expected = {(row["q"],row["r"]):row for row in json.loads(args.verify.read_bytes())}
    receipt = []
    if args.output and args.output.exists():
        receipt = json.loads(args.output.read_bytes())
    done = {(row["q"],row["r"]) for row in receipt}
    edges = table_edges()
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        lib,_,_ = compile_native(tmp,str(HERE/"moment_kernel.c"))
        native = CDLL(str(lib))
        native.accumulate.argtypes = [c_uint64,c_uint32,c_uint32,c_uint64,c_uint64,
                                      c_uint64,c_uint64,c_uint64,c_uint64,
                                      POINTER(c_int8),POINTER(c_int64)]
        native.accumulate.restype = None
        for q,r in sorted(rows,key=lambda row:row[1]):
            if (q,r) in done:
                continue
            row = run(q,r,args.workers,native,edges,args.pilot)
            if args.verify and row != expected.get((q,r)):
                raise ArithmeticError(f"receipt mismatch at q={q} r={r}")
            if row is not None and args.output:
                receipt.append(row)
                out = args.output.with_suffix(".tmp")
                out.write_text(json.dumps(sorted(receipt,key=lambda x:(x["q"],x["r"])),
                                          indent=2)+"\n",encoding="utf-8")
                os.replace(out,args.output)


if __name__ == "__main__":
    main()
