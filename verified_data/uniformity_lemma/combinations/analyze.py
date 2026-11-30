"""Reconcile every lift, gcd, pair certificate and exact indicator count offline."""
import argparse
import csv
from fractions import Fraction
from io import StringIO
from itertools import combinations
import json
from math import comb, gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]


def bezout(a, b):
    """Return positive d=gcd(a,b) and signed integral coefficients for d."""
    r0, r1 = abs(a), abs(b)
    s0, s1, t0, t1 = 1, 0, 0, 1
    while r1:
        k, remainder = divmod(r0, r1)
        r0, r1 = r1, remainder
        s0, s1 = s1, s0-k*s1
        t0, t1 = t1, t0-k*t1
    s = s0 if a >= 0 else -s0
    t = t0 if b >= 0 else -t0
    assert s*a+t*b == r0 == gcd(a, b)
    return r0, s, t


def bounded_minimum(q, pairs):
    """Smallest positive absolute value with both coefficients in [−q,q]."""
    best = None
    for x, y in pairs:
        for a in range(1, q+1):
            for b in range(-q, q+1):
                if b == 0:
                    continue
                value = a*x["H"]+b*y["H"]
                if value:
                    key = (abs(value), max(a, abs(b)), x["r"], y["r"], a, b, value)
                    if best is None or key < best:
                        best = key
    if best is None:
        return None
    absolute, _, first, second, a, b, value = best
    return dict(r1=first,r2=second,a=a,b=b,value=value,absolute_value=absolute)


def rows_at(block):
    q = block["q"]
    full = []
    for z in block["rows"]:
        r, w, g, bins = (z[k] for k in ("r","w","g","bins"))
        n = r+1-z["trace"]
        assert r <= block["X"] and (r-1) % (2*q*q) == 0 and n == z["group"][0]*z["group"][1]
        assert len(z["group"]) == 2 and all(s % q == 0 for s in z["group"])
        assert len(bins) == q and sum(bins) == 0
        integer_moments = [sum(comb((-j)%q,k)*v for j,v in enumerate(bins)) for k in range(3)]
        H = integer_moments[2]
        assert integer_moments[1] % q == 0 and H % 2 == 0
        if "inverse_check" in z:
            direct = [sum((comb((-j)%q,k)%q)*v for j,v in enumerate(bins)) for k in range(3)]
            assert direct == z["inverse_check"]
        square, h = w*w % q, H % q
        ratio = h*pow(square, -1, q) % q if w else None
        defect = H+2*square
        indicator = pow(w,q-1,q)*(1-pow(defect,q-1,q))
        assert indicator == int(w != 0 and ratio == q-2)
        full.append(dict(q=q,r=r,g=g,w=w,square=square,H=H,h=h,ratio=ratio,
                         defect=defect,target_indicator=indicator))
    assert len({z["r"] for z in full}) == len(full)
    assert all(a["r"] < b["r"] for a,b in zip(full,full[1:]))
    return full


def assess(block, full):
    q = block["q"]
    active = [row for row in full if row["w"]]
    pairs = list(combinations(active, 2))
    data = dict(q=q,X=block["X"],progression=block["progression"],
                order_candidates=block["order_candidates"],eligible=len(full),independent=len(active),
                exact_target=sum(z["target_indicator"] for z in full),
                dependent_zero=sum(not z["w"] and not z["h"] for z in full),
                min_abs_individual=min((abs(z["H"]) for z in active),default=None),
                gcd_all=gcd(*(z["H"] for z in full)),
                gcd_independent=gcd(*(z["H"] for z in active)),
                gcd_target_defects=gcd(*(z["defect"] for z in active)),
                pairs=len(pairs),
                pairs_with_gcd_in_window=sum(0<gcd(x["H"],y["H"])<q for x,y in pairs),
                pair_with_min_gcd=None, bounded_coefficients=bounded_minimum(q,pairs))
    if pairs:
        x,y = min(pairs, key=lambda xy:(gcd(xy[0]["H"],xy[1]["H"]),xy[0]["r"],xy[1]["r"]))
        d,a,b = bezout(x["H"],y["H"])
        data["pair_with_min_gcd"] = dict(r1=x["r"],r2=y["r"],H1=x["H"],H2=y["H"],a=a,b=b,d=d)
    # The ordinary sum can vanish modulo q even with a positive exact target count.
    total_h, total_s, count = 0, 0, 0
    zero_prefixes, counts_divisible_by_q = [], []
    for z in full:
        total_h += z["H"]
        total_s += z["square"]
        count += z["target_indicator"]
        if count and total_h % q == 0:
            zero_prefixes.append(z["r"])
        if count and count % q == 0:
            counts_divisible_by_q.append(z["r"])
    data.update(sum_H=total_h,sum_h_mod_q=total_h % q,sum_squares_mod_q=total_s % q,
                prefixes_with_zero_raw_sum_and_positive_count=zero_prefixes,
                prefixes_with_positive_count_zero_mod_q=counts_divisible_by_q,
                target_fraction_eligible=str(Fraction(count,len(full))) if full else None)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    doc = json.loads((HERE/"split_bins.json").read_bytes())
    blocks, rows = [], []
    for block in doc["scans"]:
        full = rows_at(block)
        blocks.append(assess(block,full))
        rows.extend(full)
    by_key = {(z["q"],z["r"]):z for z in rows}
    old = json.loads((DATA/"uniformity_wall"/"ratio"/"ratios.json").read_bytes())
    overlap = 0
    for z in old["rows"]:
        if (z["q"],z["r"]) in by_key:
            row = by_key[z["q"],z["r"]]
            assert all(row[k] == z[k] for k in ("w","square","h","ratio"))
            overlap += 1
    assert overlap == len(blocks)+1
    report = dict(scans=blocks,sweep_overlap=overlap,total_progression=sum(b["progression"] for b in blocks),
                  total_eligible=len(rows),total_independent=sum(b["independent"] for b in blocks),
                  total_exact_target=sum(b["exact_target"] for b in blocks))
    stream = StringIO(newline="")
    writer = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    for path, content in [(HERE/"lifts.csv",stream.getvalue()),
                          (HERE/"statistics.json",json.dumps(report,indent=2)+"\n")]:
        if args.write:
            path.write_text(content,encoding="ascii")
        else:
            assert content == path.read_text(encoding="ascii"), path
    print(f"{len(blocks)} complete intervals, {len(rows)} eligible, "
          f"{report['total_independent']} independent, {report['total_exact_target']} exact targets.")


if __name__ == "__main__":
    main()
