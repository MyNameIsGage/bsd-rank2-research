"""Check disjoint coverage, exact moments, lower distributions and Fricke symmetry."""
import argparse
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path
import struct
import zlib

from compute import HERE, OLD, DATA, DEADLINE, all_quartets, ranges, read


def minor(A):
    size=len(A)
    return sum((-1)**sum(h[i]>h[j] for i in range(size) for j in range(i+1,size))
               *prod(A[i][h[i]] for i in range(size)) for h in permutations(range(size)))


def rank(A):
    for size in range(len(A),0,-1):
        for rows in combinations(A,size):
            for columns in combinations(range(len(A[0])),size):
                if minor([[r[c] for c in columns] for r in rows])%3:
                    return size
    return 0


def keyset(degree):
    return product(range(3),repeat=degree)


def load_grids():
    grids={():{():0}}
    old={}
    for path in [OLD/"quartets"/(stage+".json") for stage in ("train","holdout","extension")]+[HERE/"lower.json"]:
        for row in read(path)["rows"]:
            s=tuple(row["primes"])
            target=old if len(s)==4 else grids
            assert s not in target
            bins=dict(zip(keyset(len(s)),row["bins"],strict=True))
            assert sum(prod(k)*v for k,v in bins.items())==row["mixed_integer"]
            target[s]=bins
    assert len(old)==162 and len(grids)==1+12+66+220
    return grids,old


def marginal_rhs(s,slot,key,grids,trace,logs):
    l=s[slot]
    removed=s[:slot]+s[slot+1:]
    small=grids[removed]
    e=[logs[m][l%m] for m in removed]
    backwards=tuple((x-y)%3 for x,y in zip(key,e))
    forwards=tuple((x+y)%3 for x,y in zip(key,e))
    return trace[l]*small[key]-small[backwards]-small[forwards]


def recover(s,initial,grids,trace,logs):
    result=dict(initial)
    for key in sorted(keyset(4),key=lambda x:x.count(0)):
        if key in result:
            continue
        slot=key.index(0)
        small=key[:slot]+key[slot+1:]
        result[key]=marginal_rhs(s,slot,small,grids,trace,logs)-sum(
            result[key[:slot]+(j,)+key[slot+1:]] for j in (1,2))
    return result


def stats(rows):
    return dict(rows=len(rows),digits=dict(sorted(Counter(r["digit"] for r in rows).items())),
                ranks=dict(sorted(Counter(r["rank"] for r in rows).items())),
                rank_digit_counts={str(i):[sum(r["rank"]==i and r["digit"]==j for r in rows) for j in range(3)]
                                   for i in (2,3,4)},
                zero=sum(r["digit"]==0 for r in rows),
                nonzero=sum(r["digit"]!=0 for r in rows),
                full_rank_iff_nonzero_mismatches=sum((r["rank"]==4)!=bool(r["digit"]) for r in rows),
                weighted_prediction_mismatches=sum(r["digit"]!=r["weighted_prediction"] for r in rows),
                contributing_pairs=sum(r["contributing_sign_pairs"] for r in rows),
                all_unit_sign_pairs=sum(r["all_unit_sign_pairs"] for r in rows))


def main(write=False, fresh_timings=False):
    inputs=read(HERE/"run.json")
    assert inputs["deadline_seconds"] == DEADLINE
    assert sha256((HERE/"sparse.c").read_bytes().replace(b"\r\n",b"\n")).hexdigest()==inputs["kernel_sha256"]
    windows=defaultdict(list)
    for line in (HERE/"windows.jsonl").read_bytes().splitlines():
        n,first,stop,bins,counts,secs=json.loads(line)
        assert 0<=secs<inputs["deadline_seconds"] and len(bins)==len(counts)==16
        windows[n].append((first,stop,bins,counts,secs))
    totals,old=load_grids()
    weights=read(OLD/"quartets/weights.json")["rows"]
    logs={l:{pow(g,j,l):j%3 for j in range(l-1)} for l,_,g,*_ in weights}
    tate={r[0]:r[3] for r in weights}
    trace={r[0]:r[0]+1-r[1] for r in weights}
    sel=read(DATA/"kurihara_length2_codex_audit/selmer4/result.json")["local_rows"]
    lower_checks = 0
    for s, grid in totals.items():
        assert sum(prod(k)*v for k,v in grid.items())%3 == 0
        for i in range(len(s)):
            for k in keyset(len(s)-1):
                actual = sum(grid[k[:i]+(j,)+k[i:]] for j in range(3))
                assert actual == marginal_rhs(s,i,k,totals,trace,logs)
                lower_checks += 1
    controls = read(HERE/"cusp_controls.json")["cases"]
    assert len(controls)==236 and len({r["n"] for r in controls})==5
    assert sum(r["cell"]>=0 and r["denominators_zero_mod_level"]>0 for r in controls)==46
    rows,packed=[],bytearray()
    refs=all_quartets()
    assert set(windows)=={prod(s) for s in refs}
    for s in refs:
        n=prod(s)
        parts=sorted(windows[n])
        assert [(r[0],r[1]) for r in parts]==ranges(n)
        bin_size=prod(l-1 for l in s)//162
        assert all(sum(r[3][i] for r in parts)==bin_size for i in range(16))
        initial={k:sum(r[2][i] for r in parts) for i,k in enumerate(product((1,2),repeat=4))}
        grid=recover(s,initial,totals,trace,logs)
        assert sum(grid.values())==0
        for j in range(4):
            for key in keyset(3):
                lhs=sum(grid[key[:j]+(v,)+key[j:]] for v in range(3))
                assert lhs==marginal_rhs(s,j,key,totals,trace,logs)
        for key,value in grid.items():
            reflected=tuple((-x-logs[l][53295337%l])%3 for l,x in zip(s,key))
            assert grid[reflected]==value,(s,key,value,reflected,grid[reflected])
        if s in old:
            assert grid==old[s]
        mixed=sum(prod(k)*v for k,v in initial.items())
        assert mixed==sum(prod(k)*v for k,v in grid.items())
        A=[sel[str(l)]["classes"] for l in s]
        determinant=minor(A)%3
        rank_A=rank(A)
        assert (rank_A==4)==bool(determinant)
        weight=prod(tate[l] for l in s)%3
        rows.append(dict(primes=s,conductor=n,rank=rank_A,determinant_mod3=determinant,
                         weight_product=weight,weighted_prediction=weight*determinant**2%3,
                         mixed_integer=mixed,digit=mixed%3,contributing_sign_pairs=16*bin_size,
                         all_unit_sign_pairs=81*bin_size,prior_162=s in old))
        packed.extend(struct.pack("<81q",*(grid[k] for k in keyset(4))))
    summary=dict(all=stats(rows),previously_measured=stats([r for r in rows if r["prior_162"]]),
                 new=stats([r for r in rows if not r["prior_162"]]),
                 largest_conductor=max(windows),window_count=sum(map(len,windows.values())),
                 longest_window_seconds=max(r[-1] for parts in windows.values() for r in parts),
                 full_grids_sha256=sha256(packed).hexdigest(),
                 full_grid_encoding="zlib-compressed little-endian signed int64; 81 cells in base-3 lexicographic order per quartet, ascending conductor",
                 lower_nonempty_grids=len(totals)-1,lower_residual_zeros=len(totals)-1,
                 lower_hecke_marginal_checks=lower_checks,
                 isolated_large_conductor_path_controls=len(controls),
                 intersection_check_cells=162*81,quartic_fricke_equalities=495*81,
                 quartic_hecke_marginal_equalities=495*4*27)
    csv_output="ell1,ell2,ell3,ell4,conductor,rank,det_mod3,weight_product,prediction,mixed_integer,digit,contributing_sign_pairs,all_unit_sign_pairs,prior_162\n"
    for r in rows:
        csv_output+=",".join(map(str,[*r["primes"],*list(r.values())[1:-1],int(r["prior_162"])]))+"\n"
    expected_summary = summary
    if fresh_timings:
        # The archived summary came from another timed run. Compare all of its
        # deterministic fields while retaining this transcript's maximum in the output.
        archived_maximum = read(HERE / "summary.json")["longest_window_seconds"]
        assert 0 <= archived_maximum < DEADLINE
        expected_summary = dict(summary, longest_window_seconds=archived_maximum)
    outputs={"summary.json":(json.dumps(expected_summary,indent=2)+"\n").encode(),"rows.csv":csv_output.encode()}
    for name,data in outputs.items():
        if write:
            (HERE/name).write_bytes(data)
        else:
            assert (HERE/name).read_bytes().replace(b"\r\n",b"\n")==data
    dest=HERE/"full_grids.i64le.zlib"
    if write:
        dest.write_bytes(zlib.compress(packed,9))
    else:
        assert zlib.decompress(dest.read_bytes())==packed
    print(json.dumps(summary))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this arithmetic verification.")
    parser=argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--write", action="store_true", help="replace generated summary, CSV and grid archive")
    modes.add_argument("--fresh-timings", action="store_true",
                       help="verify fresh arithmetic and deadlines against archived results while allowing a new maximum time")
    args = parser.parse_args()
    main(args.write, args.fresh_timings)
