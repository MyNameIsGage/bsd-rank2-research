"""Recompute mixed integers and normalized predictions from the committed bins."""
import json
from math import prod
from pathlib import Path

base=Path(__file__).resolve().parent
for q in (37,41):
    r=json.loads((base/f"q{q}.json").read_bytes())
    left,right=r["local_rows"]
    n=prod(r["primes"])
    assert r["n"]==n
    grid=r["histogram"]
    assert len(grid)==q*q and sum(grid)==0
    component=sum((i//q)*(i%q)*v for i,v in enumerate(grid))
    assert component==r["component_integer"]==2*r["full_integer"]
    det=(left[3]*right[4]-left[4]*right[3])%q
    predicted=left[5]*right[5]*det*det%q
    assert det==r["determinant"] and predicted==r["forecast_full"]
    assert r["full_integer"]%q==r["full_digit"]==predicted!=0
    assert r["weight_normalized_ratio"]==1
    chunks=r["windows"]
    assert chunks[0][0]==1 and chunks[-1][1]==n//2+1 and all(a[1]==b[0] for a,b in zip(chunks,chunks[1:]))
    assert sum(v[3] for v in chunks)==r["total_unit_contributions"]==prod(x-1 for x in r["primes"])
    assert all(v[2]<r["deadline_seconds"]<75 for v in chunks)
    print(q,r["primes"],r["full_integer"],r["full_digit"],r["weight_normalized_ratio"])
