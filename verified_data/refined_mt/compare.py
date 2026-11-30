"""Join the independent analytic and finite-field receipts and export all 201 rows."""
import csv
import json
from math import comb, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read_lines(path):
    return [json.loads(line) for line in path.read_bytes().splitlines()]


def inputs(label, q):
    folder = HERE / label
    if label == "194040":
        local = read_lines(folder / "primes.jsonl")
        analytic = json.loads((folder / "bins.json").read_bytes())["rows"]
    else:
        local = read_lines(folder / f"arithmetic-{q}.jsonl")
        if label == "389":
            analytic = read_lines(folder / f"moments-{q}.jsonl")
        else:
            analytic = json.loads((folder / "moments.json").read_bytes())["rows"]
    return ([x for x in rows if x["q"] == q] for rows in (local, analytic))


def main():
    table = []
    for label,curve,sha,components,c,t,qs in [
        ("389","389a1",1,2,1,1,[5,7,11,13]),
        ("194040","194040.cu1",4,2,4,2,[5,7]),
        ("53295337","53295337.a1",9,1,1,1,[5,7]),
    ]:
        for q in qs:
            arithmetic, analytic = inputs(label, q)
            assert sum(bool(x["w"]) for x in arithmetic) == 20
            assert all(l["r"] < r["r"] for l,r in zip(arithmetic,arithmetic[1:]))
            for local,symbol in zip(arithmetic,analytic,strict=True):
                r,g = local["r"],local["g"]
                assert r == symbol["r"] and g == symbol["g"] and (r-1) % q**2 == 0
                assert len(local["group"]) == 2 and all(n%q == 0 for n in local["group"])
                trace = local.get("trace",local.get("a_r"))
                assert prod(local["group"]) == r+1-trace
                p1,p2 = local.get("columns",local.get("kummer_columns"))
                w = (p1[0]*p2[1]-p1[1]*p2[0])%q
                assert w == local["w"]
                bins = symbol["bins"]
                assert sum(bins) == 0 and len(bins) == q
                assert sum(((-j)%q)*b for j,b in enumerate(bins))%q == 0
                h = sum(comb((-j)%q,2)*b for j,b in enumerate(bins))%q
                stored = symbol["moments"][2] if "moments" in symbol else symbol["h"]
                assert h == stored
                bare = -2*sha*w*w%q
                normalized = -components*sha*c*pow(t,-2,q)*w*w%q
                table.append(dict(curve=curve,q=q,r=r,g=g,w=w,h=h,
                                  unit=h*pow(w,-2,q)%q if w else "",
                                  full_period_h=h*pow(components,-1,q)%q,
                                  bare_prediction=bare,period_and_local_prediction=normalized,
                                  bare_match=int(h==bare),normalized_match=int(h==normalized)))
            part = [x for x in table if x["curve"]==curve and x["q"]==q and x["w"]]
            print(curve,q,"bare",sum(x["bare_match"] for x in part),
                  "normalized",sum(x["normalized_match"] for x in part),"of",len(part))
    assert len(table)==201
    with (HERE/"comparison.csv").open("w",encoding="ascii",newline="") as target:
        writer=csv.DictWriter(target,fieldnames=table[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for verification")
    main()
