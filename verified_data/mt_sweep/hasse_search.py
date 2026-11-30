"""Independent exhaustive check of split primes in 1 mod 2q², through --limit.

Fully split implies |E(F_r)|=q²m and each group element is killed by qm.
Hasse bounds m; two rational points reject most primes. Every survivor is
classified with PARI ellgroup, including false positives from x-only tests.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as c
import json
from math import isqrt, prod
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "prime16231"))
from finite_layer import compile_native
from split_verify import find_basis, verify


def progression_sieve(maximum, q):
    sieve = bytearray([1]) * (maximum + 1)
    for i in range(2, isqrt(maximum) + 1):
        if sieve[i]:
            sieve[i*i::i] = bytes((maximum - i*i)//i + 1)
    primes = [i for i in range(3, maximum+1, 2) if sieve[i] and i != q]
    roots = [(-pow(2*q*q, -1, p)) % p for p in primes]
    return (c.c_uint32 * len(primes))(*primes), (c.c_uint32 * len(primes))(*roots)


def run(q, minimum, maximum, workers, gp, out):
    step = 2*q*q
    first = max(1, (minimum-1)//step+1)
    last = (maximum-1)//step+1
    if first >= last or maximum >= 2**50 or q < 5 or any(q%i == 0 for i in range(2, isqrt(q)+1)):
        raise ValueError("Use a nonempty interval below 2^50 and a prime q >= 5")
    if (isqrt(4*maximum)+2)//(q*q)+1 > 8000:
        raise ValueError("Native baby-step table limit exceeded")
    primes, roots = progression_sieve(isqrt(maximum), q)
    t0 = time.monotonic()
    u64, u32, u8 = c.c_uint64, c.c_uint32, c.c_ubyte
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        lib, _, compiler = compile_native(tmp, HERE / "hasse_kernel.c")
        native = c.CDLL(str(lib))
        search = native.search_block
        search.restype = u64
        search.argtypes = [u32,u64,u32,u32,c.POINTER(u32),c.POINTER(u32),u32,
                           c.POINTER(u8),c.POINTER(u64),c.POINTER(u64)]
        def block(k):
            n = min(65536, last-k)
            block_limit = 1 + step*(k+n-1)
            bound = (isqrt(4*block_limit)+2)//(q*q)+1
            composite, kept, stats = (u8*n)(), (u64*n)(), (u64*2)()
            m = search(q,k,n,bound,primes,roots,len(primes),composite,kept,stats)
            return stats[0], stats[1], list(kept[:m])
        with ThreadPoolExecutor(max_workers=workers) as pool:
            blocks = list(pool.map(block, range(first,last,65536)))
        if os.name == "nt":
            from _ctypes import FreeLibrary
            del search
            FreeLibrary(native._handle)
    candidates = [r for _, _, values in blocks for r in values]
    program = "E=ellinit([0,1,1,-2,0]);\n"
    program += "\n".join(f"print([{r},ellgroup(E,{r})]);" for r in candidates)
    result = subprocess.run([gp, "-fq"], input=program+"\nquit\n", text=True, capture_output=True, check=True)
    if result.stderr.strip():
        raise ValueError(result.stderr)
    groups = [json.loads(line) for line in result.stdout.splitlines()]
    if [r for r,_ in groups] != candidates:
        raise ValueError("Missing PARI confirmation")
    hits = [r for r,g in groups if len(g)==2 and g[1]%q==0]
    independent = []
    for r, g in groups:
        if r in hits:
            basis = find_basis(q,r,prod(g))
            verify(q,r,basis)
            independent.append(dict(r=r,independent_torsion_points=basis))
        elif r <= 500000:
            # Count the affine roots of (2y+1)^2=4(x^3+x^2-2x)+1.
            squares = {y*y%r for y in range(1,(r+1)//2)}
            order = 1
            for x in range(r):
                discriminant = (4*(x*x*x+x*x-2*x)+1)%r
                order += 1 if discriminant==0 else 2*int(discriminant in squares)
            if order != prod(g):
                raise ArithmeticError(f"Inconsistent curve orders at {r}")
            independent.append(dict(r=r,enumerated_order=order,excludes_split=order%(q*q)!=0))
    record = dict(q=q,exclusive_lower=minimum,inclusive_upper=maximum,
                  progression_primes=sum(b[0] for b in blocks),passed_first_point=sum(b[1] for b in blocks),
                  survivors=len(groups),groups=groups,split_primes=hits,survivor_certificates=independent,
                  seconds=round(time.monotonic()-t0,3),compiler=compiler,workers=workers)
    if out:
        out.write_text(json.dumps(record,indent=2)+"\n",encoding="utf8")
    print({k:v for k,v in record.items() if k not in ("groups","survivor_certificates")},flush=True)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q",type=int,required=True)
    parser.add_argument("--after",type=int,default=0)
    parser.add_argument("--limit",type=int,required=True)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if not __debug__:
        parser.error("Run without -O for the explicit torsion-basis checks.")
    run(args.q,args.after,args.limit,args.workers,args.gp,args.output)
