"""Bound and exhaust every possible smaller eligible conductor after applying the length bound."""
from itertools import combinations
import json
from math import prod
from pathlib import Path
import subprocess
import sys

here=Path(__file__).resolve().parent
bound=641173
gp=r"""test()={
my(A=[1,-1,0,94,9],v=List());
forprime(l=2,100,if(l%3==1, my(G=ellgroup(ellinit(A,l)),d=sum(i=1,#G,if(G[i]%3,0,1)));
listput(v,[l,G,d])));
print(Vec(v))};
iferr(test(),e,print(e);quit(1));quit(0)
"""
p=subprocess.run([sys.argv[1],"-fq"],input=gp,capture_output=True,text=True,timeout=60,check=True)
assert not p.stderr,p.stderr
counts=json.loads(p.stdout)
primes=[l for l,g,d in counts if d==1]
assert len(primes)>=5 and prod(primes[:3])*101>bound and prod(primes[:5])>bound
values={r["n"]:r for r in json.loads((here/"summary.json").read_text())["quartets"]}
small=[values[prod(s)] for s in combinations(primes,4) if prod(s)<=bound]
assert min(r["n"] for r in small if r["digit"]) == bound
out=dict(gp_deadline_seconds=60,scan_limit=100,group_invariants_and_dimension=counts,
         all_eligible_primes_through_100=primes,fourth_prime_above_scan_floor=101*prod(primes[:3]),
         five_prime_floor=prod(primes[:5]),quartets_up_to_target=sorted(small,key=lambda r:r["n"]))
(here/"minimum_conductor.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")
print(primes,[(r['n'],r['digit']) for r in sorted(small,key=lambda r:r['n'])])
