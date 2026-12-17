"""Check saved outputs. Complex magnitudes below are descriptive, never error bounds."""
import ast
from collections import defaultdict
import hashlib
import re
from pathlib import Path

BASE = Path(__file__).resolve().parent


def lines(name, prefix=""):
    return [s for s in (BASE / (name + ".txt")).read_text().splitlines()
            if s.startswith(prefix)]


def number(s):
    return complex(s.replace(" ", "").replace("*I", "j"))


def data(line):
    return ast.literal_eval(line.split("=", 1)[1])


def ray(name, p):
    rows = lines(name, "L,A=")
    L = [number(s.split("[")[1].split(",")[0]) for s in rows]
    der = [number(s.split("=")[1]) for s in lines(name, "derivative=")]
    eps = [float(s.rsplit(",", 1)[1][:-1].replace(" ", ""))
           for s in lines(name, "k,epsilon")]
    assert len(eps) == len(L) == len(der) == p-1 and max(eps) < 1e-14
    assert all(abs(x-y.conjugate()) < 1e-14 for x, y in zip(L, reversed(L)))
    print(name, "conjugates", len(L), "max FE discrepancy", max(eps))
    if p == 7:
        rel = lines(name, "relation")
        assert len(rel) == 6
        assert all("[5, 5, 5, 10, 4, 6, 1]~" in s for s in rel)
        res = max(float(s.rsplit(",", 1)[1][:-1].replace(" ", "")) for s in rel)
        print("max lindep residual", res)
        assert res < 1e-15
    else:
        print("max |L|", max(map(abs, L)), "|derivatives|", list(map(abs, der)))
        assert max(map(abs, L)) < 1e-16 and min(map(abs, der)) > 1
    return L, der


def main():
    digest = hashlib.sha256((BASE/"codex_round2_preregistered_predictions.json").read_bytes())
    assert digest.hexdigest() == "7a331181f092bf01b1d87196d6bc5f364f854539479d39bc71ed31915c6b4741"
    print("preregistration sha256", digest.hexdigest())
    for p in [7, 5]:
        x, y = ray(f"ray{p}", p), ray(f"ray{p}b", p)
        assert all(abs(a-b) < 1e-13 for u, v in zip(x, y) for a, b in zip(u, v))
    assert data(lines("pari_fe")[0])[1] <= -50
    roots = lines("roots", "k,Artin")
    assert len(roots) == 10
    assert max(float(row.split(",")[-2].replace(" ", "")) for row in roots) < 2e-37
    assert [s.split("=[")[1][0] for s in lines("heights", "rho,ratio")] == ["2","4"]
    assert [s[-3:] for s in lines("heights", "rho,ratio")] == [" 4]", " 0]"]
    assert data(lines("cyclotomic", "Euler")[0]) == [2,3,5,4]
    assert len(lines("analytic_inputs")) == 18
    for row in lines("analytic_inputs"):
        id_, _, _, _, x = data(row)
        assert abs(x-{"1058d1": 25, "681b1": 9}.get(id_, 1)) < 1e-12

    det = defaultdict(list)
    outside = []
    for s in lines("determinants"):
        if not s[0].isdigit():
            continue
        label, q, r, record = s.split(" ", 3)
        assert record.endswith(", 1]")
        tail = record.rsplit(", ", 5)[1:]
        bare, pred, obs, ratio, ok = ast.literal_eval("[" + ", ".join(tail))
        assert ok and pred == obs
        if label == "3264i2" and bare:
            assert ratio == pow(4, -1, int(q))
        if label.startswith("65a1") and q == "5":
            outside.append((label, r, obs))
            continue
        det[label].append(int(obs != 0))
    print("Supplementary q | N", outside)
    assert len(outside) == 6
    print("label rows nonzero", {k: [len(v),sum(v)] for k,v in det.items()})
    assert sum(map(len, det.values())) == 70
    assert sum(map(sum, det.values())) == 66
    for label in ["65a1","123a1","1746b1","1752e1"]:
        assert len(det[label]) == 6

    groups = defaultdict(list)
    for row in lines("lifting"):
        if not row[0].isdigit():
            continue
        N, r, h, tr, c0, rest = row.split(" ", 5)
        oq, raw, ideal, scalars = map(ast.literal_eval, re.findall(r"\[[^]]*\]", rest)[:4])
        assert oq[0] == oq[1]
        if h in ("25", "9"):
            assert row.endswith(", 1]") and not scalars
        groups[N,h].append((r, int(c0), ideal, scalars))
    for (N, h), v in groups.items():
        print("N,group,rows,c0 nonzero,no unit scalar,unequal ideal orders",
              N, h, len(v), sum(c != 0 for _,c,_,_ in v), sum(not s for *_,s in v),
              [(r,o) for r,_,o,_ in v if o[0] != o[1]])
    assert [len(v) for v in groups.values()] == [20,20,12,20]
    assert {r: o for r, _, o, _ in groups["681","9"] if o[0] != o[1]} == {
        "37": [2,4], "199": [2,4], "271": [8,2]}
    assert ("271", 0, [2,2], [2]) in groups["1058","5"]
    assert [sum(c != 0 for _,c,_,_ in v) for v in groups.values()] == [15,16,9,16]
    assert any(r == "751" and o == [6,2] for r,_,o,_ in groups["1058","25"])
    assert "SL2(F5),trace2=[120, 25]" in lines("controls")
    ss = [data(s) for s in lines("supersingular", "n,raw")]
    assert [v[3] for v in ss] == [6,10,115,6,17,15,33]
    assert all(a == b and a != old for _,_,_,a,old,_,b in ss)
    assert [data(s)[0] for s in lines("split", "v(")] == [10]*3
    layer = lines("layer433")
    assert "exact_inversion_antisymmetry=True" in layer
    assert [c % 433**2 for c in data(lines("layer433","moments")[0])] == [
        0, 0, 0, 41027, 32204, 22206, 140797]
    assert layer[-1] == "FE_c4=32204"
    print("Supersingular, Tate and integer layer checks passed.")


if __name__ == "__main__":
    main()
