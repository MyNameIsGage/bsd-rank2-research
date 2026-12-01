"""Verify every mixed integer, local minor and Hecke marginal from the receipts."""
import argparse
from collections import Counter
from itertools import combinations, product
import json
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]


def read(path):
    return json.loads(path.read_bytes())


def determinant(matrix):
    if not matrix:
        return 1
    return sum((-1)**i * v * determinant([row[:i]+row[i+1:] for row in matrix[1:]])
               for i,v in enumerate(matrix[0]))


def image_rank(matrix):
    for k in reversed(range(1, len(matrix)+1)):
        for rows in combinations(matrix,k):
            for columns in combinations(range(4),k):
                if determinant([[r[j] for j in columns] for r in rows]) % 3:
                    return k
    return 0


def rank_summary(rows):
    quartets = [r for r in rows if len(r["primes"])==4]
    return dict(conductors=len(rows),lower_by_length=[sum(len(r["primes"])==k for r in rows) for k in (1,2,3)],
                sign_pairs=sum(r["sign_pairs"] for r in rows),quartets=len(quartets),
                ranks={str(k):sum(r["rank"]==k for r in quartets) for k in (2,3,4)},
                quartic_units=sum(r["digit"]!=0 for r in quartets),
                quartic_digits={str(v):sum(r["digit"]==v for r in quartets) for v in range(3)})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    weights = read(HERE/"weights.json")["rows"]
    local = read(DATA/"kurihara_length2_codex_audit/selmer4/result.json")["local_rows"]
    ell_list = [r[0] for r in weights]
    tate = {r[0]:r[3] for r in weights}
    frobenius = {ell:ell+1-n for ell,n,*_ in weights}
    logs = {}
    for ell,n,g,w,z,b in weights:
        assert n==prod(local[str(ell)]["group"]) and pow(g,(ell-1)//3,ell)==z
        assert pow(z,w,ell)==b!=1 and w in (1,2)
        logs[ell]={pow(g,i,ell):i%3 for i in range(ell-1)}
        assert len(logs[ell])==ell-1
    results, grids = {}, {():{():0}}
    by_stage = {}
    for stage in ("train","holdout","extension"):
        rows = read(HERE/(stage+".json"))["rows"]
        stage_rows = []
        for r in rows:
            s=tuple(r["primes"])
            assert s not in results and prod(s)==r["n"]
            cells = list(product(range(3),repeat=len(s)))
            assert len(cells)==len(r["bins"]) and sum(r["bins"])==0
            grid=dict(zip(cells,r["bins"]))
            grids[s]=grid
            mixed = sum(prod(k)*v for k,v in grid.items())
            assert mixed == r["mixed_integer"] and mixed%3==r["digit"]
            assert 2*r["sign_pairs"]==prod(p-1 for p in s)
            assert r["pairs_per_bin"]*len(grid)==r["sign_pairs"]
            matrix = [local[str(p)]["classes"] for p in s]
            out = {k:r[k] for k in ("primes","n","sign_pairs","mixed_integer","digit")}
            out["rank"]=image_rank(matrix)
            if len(s)==4:
                out["determinant_mod3"]=determinant(matrix)%3
                out["tate_product"]=prod(tate[p] for p in s)%3
                prediction=out["tate_product"]*out["determinant_mod3"]**2 % 3
                assert r["digit"]==prediction
                assert bool(r["digit"])==(out["rank"]==4)
            else:
                assert r["digit"]==0
            results[s]=out
            stage_rows.append(out)
        by_stage[stage]=rank_summary(stage_rows)
    checked = 0
    for s,row in results.items():
        for i,ell in enumerate(s):
            shorter=s[:i]+s[i+1:]
            small=grids[shorter]
            shift=[logs[l][ell%l] for l in shorter]
            for key,value in small.items():
                marginal=sum(grids[s][key[:i]+(z,)+key[i:]] for z in range(3))
                rhs = frobenius[ell]*value
                for sign in (-1,1):
                    rhs -= small[tuple((u+sign*v)%3 for u,v in zip(key,shift))]
                assert marginal==rhs,(s,ell,key)
                checked+=1
    for tag in ("D2a","D2b","D2c"):
        old=read(DATA/f"kurihara_length2_codex_audit/discovery/{tag}-result.json")
        bins=list(grids[tuple(sorted(old["primes"]))].values())
        assert bins==sum(old["integer_bins"],[])
    for independent in read(HERE.parent/"cochain/scalar_crosscheck.json"):
        s=tuple(independent["auxiliaries"])
        assert results[s]["digit"]==independent["digit_mod_3"]
        assert independent["weighted_integer_in_inverse_log_representatives"] == sum(
            prod((-x)%3 for x in exps)*v for exps,v in grids[s].items())
    all_subsets=set(combinations(ell_list,4))
    tested={s for s in results if len(s)==4}
    assert tested=={s for s in all_subsets if prod(s)<=20_000_000}
    first=min((r for r in results.values() if len(r["primes"])==4 and r["rank"]==4),
              key=lambda r:r["n"])
    assert first["n"]==641173 and first["mixed_integer"]==5507
    full_ranks=Counter(image_rank([local[str(p)]["classes"] for p in s]) for s in all_subsets)
    report=dict(stages=by_stage,total=rank_summary(results.values()),reference=first,
                hecke_marginal_cells=checked,fourier_control_cells=27,independent_scalar_controls=2,
                original_twelve_quartet_ranks={str(i):full_ranks[i] for i in sorted(full_ranks)},
                quartets=sorted([row for row in results.values() if len(row["primes"])==4],key=lambda r:r["n"]))
    path=HERE/"summary.json"
    if args.write:
        path.write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    else:
        assert report==read(path)
    print(json.dumps({k:v for k,v in report.items() if k!="quartets"}))


if __name__=="__main__":
    main()
