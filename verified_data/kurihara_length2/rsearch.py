"""Search for eligible split primes r for the tame Mazur-Tate witness on 389a1.

Eligible: r prime, r = 1 mod 2q^2, r != 389, a_r = 2 mod q^2 (equivalently q^2 | #E(F_r) given
q^2 | r-1), and both invariant factors of E(F_r) divisible by q (Frobenius trivial on E[q]).

The progression r = 1 + 2 q^2 k is cut into blocks of BLOCK values of k; each block is scanned by a
separate gp process. Every block's result (prime count, trace checksum, hits) is appended to a
JSON-lines file so the search can be resumed. New code (Claude, 2026-12-01).

usage: python rsearch.py --gp GP --q 139 --kmax 300000000 --workers 28
"""
import argparse, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed

BLOCK = 2_000_000

GP_BLOCK = r"""
E=ellinit([0,1,1,-2,0]);
q=%(q)d; m=2*q^2; q2=q^2; np=0; cs=0; hits=List();
{for(k=%(k0)d,%(k1)d-1, r=1+m*k; if(r==389||!isprime(r), next); np++; a=ellap(E,r); cs=(cs+a)%%1000000007;
  if((a-2)%%q2==0, G=ellgroup(E,r); if(#G==2 && G[2]%%q==0, listput(hits,[r,a,G]))))};
print("RESULT ", np, " ", cs, " ", Vec(hits));
quit
"""

def run_block(gp, q, k0, k1):
    t = time.time()
    out = subprocess.run([gp, "-q", "-s", "64M"], input=GP_BLOCK % dict(q=q, k0=k0, k1=k1),
                         text=True, capture_output=True, check=True).stdout
    line = [l for l in out.splitlines() if l.startswith("RESULT ")][0].split(" ", 3)
    hits = []
    body = line[3].strip()
    if body not in ("[]",):
        # parse "[[r, a, [n1, n2]], ...]" via gp-like syntax -> python
        hits = json.loads(body.replace(" ", ""))
    return dict(q=q, k0=k0, k1=k1, rmin=1 + 2*q*q*k0, rmax=1 + 2*q*q*(k1-1), primes=int(line[1]),
                trace_checksum=int(line[2]), hits=hits, seconds=round(time.time()-t, 2))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gp", required=True); ap.add_argument("--q", type=int, required=True)
    ap.add_argument("--kmax", type=int, required=True); ap.add_argument("--workers", type=int, default=28)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    out = a.out or os.path.join(os.path.dirname(os.path.abspath(__file__)), f"rsearch_q{a.q}.jsonl")
    done = set()
    if os.path.exists(out):
        for l in open(out):
            d = json.loads(l); done.add(d["k0"])
    blocks = [(k0, min(k0 + BLOCK, a.kmax)) for k0 in range(0, a.kmax, BLOCK) if k0 not in done]
    print(f"q={a.q}: {len(blocks)} blocks to run, {len(done)} done", flush=True)
    with ThreadPoolExecutor(a.workers) as ex, open(out, "a") as f:
        futs = {ex.submit(run_block, a.gp, a.q, k0, k1): k0 for k0, k1 in blocks}
        for fu in as_completed(futs):
            d = fu.result(); f.write(json.dumps(d) + "\n"); f.flush()
            if d["hits"]:
                print("HIT", d["hits"], flush=True)

if __name__ == "__main__":
    main()
