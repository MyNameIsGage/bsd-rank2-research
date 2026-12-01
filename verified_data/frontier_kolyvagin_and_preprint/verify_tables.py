"""Check the manuscript's arithmetic against the archived per-support records."""
from collections import Counter
import csv
from itertools import combinations
import json
from math import isqrt
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
DATA = HERE.parent
ROOT = DATA.parent
TEX = (ROOT / "paper/rank2_bsd_389a1.tex").read_text(encoding="utf8")
def get(path):
    return json.loads(path.read_text(encoding="utf8"))

def primes(lo, hi):
    return [p for p in range(lo,hi+1) if all(p%d for d in range(2,isqrt(p)+1))]

qs = primes(48859, 49003)
assert len(qs) == 12 and primes(3761,3761)==[3761] and 48893==13*3761
rows = {}
for line in TEX.splitlines():
    clean = line.replace(r"\,", "").replace(r"\(", "").replace(r"\)", "")
    found = re.fullmatch(r"(4[89]\d{3})&(-?\d+)&(\d+)&(\d+)&(\d+)&1\\\\(?:\\bottomrule)?", clean)
    if found:
        p, trace, c, reg, eps = map(int, found.groups())
        assert p not in rows and (c-eps*reg)%p==0 and c%p
        rows[p] = [trace,c,reg,eps]
assert list(rows)==qs
boundary = get(HERE/"prime48859/result.json")
assert boundary["c0_through_c2_mod_q"] == [0,0,rows[48859][1]]
assert boundary["unit_disks"] == 48859*48858 and boundary["paired_parents"] == 24429
late = DATA/"selmer_determinant_and_sw49k"
for v in get(late/"large_q/summary.json")["rows"]:
    assert rows[v["prime"]]==[v[x] for x in ("trace","c2","regulator","euler")]
earlier = [e for e in map(json.loads,(ROOT/"ledger.jsonl").read_text(encoding="utf8").splitlines())
           if "fixed_primes_389a1" in e and isinstance(e["fixed_primes_389a1"],dict)
           and "rows" in e["fixed_primes_389a1"]]
for e in earlier:
    for v in e["fixed_primes_389a1"]["rows"]:
        if all(k in v for k in ("p","a_p","c2","R_gamma","eps")):
            assert rows[v["p"]]==[v[k] for k in ("a_p","c2","R_gamma","eps")]
family = (13,19,31,37,43,103,109,157,163,271,307,313)
seen = set()
counts = Counter()
for row in csv.DictReader((late/"quartets/rows.csv").open(encoding="utf8")):
    support = tuple(int(row["ell"+str(i)]) for i in range(1,5))
    assert support not in seen
    seen.add(support)
    rk,digit = int(row["rank"]), int(row["digit"])
    expected = int(row["weight_product"]) * int(row["det_mod3"])**2 % 3
    assert digit == int(row["mixed_integer"])%3 == expected
    assert (rk==4)==bool(digit)
    counts[rk,digit] += 1
assert seen==set(combinations(family,4))
assert counts=={(2,0):5,(3,0):209,(4,1):139,(4,2):142}
assert (HERE/"audit/heegner5.txt").read_text().rstrip().endswith("PASS")
assert "mixed integer 1955; mod 5 0" in (HERE/"audit/tamagawa.txt").read_text()
assert "both signs of the target have exact 3-division points" in (HERE/"derived/division.log").read_text()
assert "P=[5]Q+R has the required quintic" in (HERE/"derived/translate.log").read_text()
assert "r=809 order=800 num roots=5 nondivisible signs=10/10" in (HERE/"derived/local.log").read_text()
ct196=get(HERE/"ct196/marked_square.json")
assert ct196["CT_numerator_squared"]==(ct196["c1_divided_by_25"]*ct196["height_determinant"]*
                                      pow(ct196["c3"]*ct196["height_on_MW_line"],-1,5))%5==4
assert "squared = 1 mod 5" in (HERE/"ct2834/replay.txt").read_text()
print("Primes from 48869 through 49003:", *qs[1:])
print("48893 = 13 * 3761; verified all 12 printed unit ratios including the 48859 boundary.")
print("495 distinct quartets; ranks and digits:", sorted(counts.items()))
print("Exact field and Tamagawa receipts present. Marked CT numerator squares: 1, 4.")
