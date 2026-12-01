"""Replay the integer grids and local Tate-weight square class from the bounded run."""
import json
from pathlib import Path
from math import prod
from itertools import product
HERE=Path(__file__).resolve().parent


def main():
    if not __debug__:raise SystemExit("Enable Python assertions.")
    rows=json.loads((HERE/"check.json").read_bytes())
    raw=(HERE/"local.txt").read_text(encoding="utf8").splitlines()
    groups=[json.loads(line[6:]) for line in raw if line.startswith("local ")]
    assert [x[:4] for x in groups]==[[11,10,[10],2],[41,40,[40],6]]
    weights=[]
    logs={}
    for p,num,cyc,g,H,T,reduced,zeta,b in groups:
        assert pow(g,(p-1)//5,p)==zeta
        assert pow(zeta,b,p)==reduced!=1 and pow(reduced,5,p)==1
        weights.append(b)
        logs[p]={pow(g,j,p):j%5 for j in range(p-1)}
    assert weights==rows["weights"]
    grids={}
    for row in rows["rows"]:
        I=tuple(row["primes"])
        assert prod(I)==row["n"] and row["seconds"]<row["gp_timeout"]==75
        grid=dict(zip(product(range(5),repeat=len(I)),row["integer_bins"],strict=True))
        assert row["signed_integer"]==sum(prod(j)*v for j,v in grid.items())
        assert row["residue"]==row["signed_integer"]%5
        for j,v in grid.items():
            opp=tuple((-a-logs[p][423801%p])%5 for p,a in zip(I,j))
            assert grid[opp]==v
        for i,p in enumerate(I):
            J=I[:i]+I[i+1:]
            for j,v in grids[J].items():
                shifts=tuple(logs[h][p%h] for h in J)
                f=tuple((a+b)%5 for a,b in zip(j,shifts))
                b=tuple((a-b)%5 for a,b in zip(j,shifts))
                assert sum(grid[j[:i]+(k,)+j[i:]] for k in range(5))==2*v-grids[J][f]-grids[J][b]
        grids[I]=grid
    numer=rows["rows"][-1]["signed_integer"]
    assert numer==-311132 and rows["rows"][0]["signed_integer"]==10000
    c=numer*pow(prod(weights),-1,5)%5
    assert c==rows["reference_free_representative"]==4
    assert pow(c,2,5)==pow(rows["candidate_full_unit"],2,5)==1
    print("Four exact supports, all Fricke and Hecke checks, two local logs and the square class passed.")


if __name__=="__main__":
    main()
