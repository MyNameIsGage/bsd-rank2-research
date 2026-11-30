"""End-to-end search for the first nonzero eligible moment on 389a1.

Default selection: all primes 5..100. Use --primes 107 for the separate
supersingular control. Each q starts at r=1 and resumes above a zero until
it has a nonzero moment. The saved table comes from verify_receipts.py.
"""

import argparse
import json
from math import prod
from pathlib import Path
import subprocess
import sys
import tempfile

from split_search import HERE, PRIMES, search


def trace(p):
    """Exact a_p from elementary counting, including characteristic two."""
    if p == 2:
        return p - sum((y*y+y-x**3-x*x+2*x)%p == 0 for x in range(p) for y in range(p))
    squares = {y*y % p for y in range(1,p)}
    discriminants = [(1+4*(x**3+x*x-2*x))%p for x in range(p)]
    return sum(0 if d == 0 else (-1 if d in squares else 1) for d in discriminants)


def image_witness(q):
    """Find an irreducible Frobenius characteristic polynomial modulo q."""
    for ell in [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71]:
        if ell == q:
            continue
        a = trace(ell)
        delta = (a*a-4*ell)%q
        if pow(delta,(q-1)//2,q) == q-1:
            return {"ell":ell,"trace":a,"discriminant_mod_q":delta}
    raise ArithmeticError(f"No irreducibility witness in test set for {q}")


def candidates(q, args, program):
    """Yield every eligible r in order, with a verifiable search interval."""
    after = 1
    if args.scan == "pari":
        while True:
            row = search(args.gp,program,q,after,1)
            assert row["a_q"]==trace(q)
            hit = row["hits"][0]
            yield hit
            after=hit["r"]
    else:
        from hasse_search import run as hasse_interval
        upper = 32*q**4
        while True:
            segment=hasse_interval(q,after,upper,args.workers,args.gp,None)
            groups=dict(segment["groups"])
            for r in segment["split_primes"]:
                yield {"r":r,"trace":r+1-prod(groups[r]),"invariant_factors":groups[r],
                       "segment_exclusive_lower":after,"segment_inclusive_upper":upper,
                       "primes_in_segment":segment["progression_primes"]}
            after,upper=upper,2*upper


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--primes",type=int,nargs="+",default=PRIMES)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--scan",choices=("pari","hasse"),default="hasse",
                        help="use the fast Hasse sieve or count each progression prime with GP")
    parser.add_argument("--engine",choices=("cpu","gpu"),default="cpu")
    parser.add_argument("--out",type=Path,help="save all completed rows and zero attempts as JSON")
    args = parser.parse_args()
    if not __debug__ or not 1<=args.workers<=64 or not set(args.primes).issubset((*PRIMES,107)):
        parser.error("enable assertions and select primes in 5..100 or 107")
    program = HERE.joinpath("split_search.gp").read_text(encoding="utf8")
    results = []
    with tempfile.TemporaryDirectory() as scratch:
        path = Path(scratch)/"one.json"
        for q in args.primes:
            attempts, previous = [], 1
            for hit in candidates(q,args,program):
                r = hit["r"]
                path.unlink(missing_ok=True)
                if args.engine == "gpu":
                    command = ["gpu_moment.py","--gp",args.gp,"--pair",str(q),str(r),"--out",str(path)]
                else:
                    command = ["moment_search.py","--q",str(q),"--r",str(r),
                               "--workers",str(args.workers),"--output",str(path)]
                subprocess.run([sys.executable,"-B",str(HERE/command[0]),*command[1:]],check=True)
                result = json.loads(path.read_bytes())
                moments = result["moments"] if args.engine=="gpu" else result[0]["inverse_moments"]
                assert moments[:2] == [0,0]
                attempts.append({**hit,"after_r":previous,"moments":moments})
                if moments[2]:
                    break
                previous = r
            record = {"q":q,"a_q":trace(q),"image_witness":image_witness(q),"attempts":attempts}
            results.append(record)
            print(json.dumps(record),flush=True)
            if args.out:
                temp = args.out.with_suffix(".tmp")
                temp.write_text(json.dumps(results,indent=2)+"\n",encoding="utf8")
                temp.replace(args.out)


if __name__ == "__main__":
    main()
