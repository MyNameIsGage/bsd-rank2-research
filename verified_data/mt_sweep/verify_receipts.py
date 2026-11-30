"""Cross-check the full finite certificate, optional independent minimality runs, and report.

This fast check validates archived arithmetic and both moment outputs. Run
sweep.py to repeat the exhaustive progression scan and full modular symbols.
"""

import argparse
from collections import defaultdict
import json
from math import comb

from split_search import HERE, PRIMES
from split_verify import prime, verify
from sweep import image_witness, trace


HIGHLIGHT = {19,29,31,43,59,61,67,71,79,83,89,97}
CASES = (*PRIMES,107)
CERTIFICATE = HERE/"certificates.json"
REPORT = HERE.parents[1]/"synthesis/supersingular_ota_sweep.md"


def load_rows(name):
    return json.loads((HERE/name).read_bytes())


def keyed(rows):
    index = {(row["q"],row["r"]):row for row in rows}
    assert len(index) == len(rows)
    return index


def certificates():
    assert tuple(q for q in range(5,101) if prime(q)) == PRIMES
    assert all(trace(q)%q for q in (*PRIMES,101,103)) and trace(107)==0
    scans = defaultdict(list)
    keys = set()
    for file in [HERE/"split_first.json", HERE/"split_107.json", *sorted(HERE.glob("split_after_*.json"))]:
        for row in load_rows(file.name):
            q = row["q"]
            assert trace(q)==row["a_q"] and len(row["hits"])==1
            hit = row["hits"][0]
            assert (q,hit["r"]) not in keys
            keys.add((q,hit["r"]))
            scans[q].append((row["after_r"],hit))
    assert set(scans)==set(CASES)
    bases = keyed(load_rows("split_bases.json"))
    forward = {}
    for file in sorted(HERE.glob("moment*.json")):
        for key,row in keyed(load_rows(file.name)).items():
            if key in forward:
                assert forward[key]==row
            forward[key]=row
    inverse = keyed([json.loads(line) for line in (HERE/"gpu_replay.jsonl").read_text().splitlines()])
    assert keys==bases.keys()==forward.keys()==inverse.keys()
    result = []
    for q in CASES:
        previous, previous_h, count = 1,0,0
        attempts = []
        for after,hit in sorted(scans[q]):
            r=hit["r"]
            assert after==previous and previous_h==0 and r>previous
            key=(q,r)
            fwd,rev=forward[key],inverse[key]
            verify(q,r,bases[key]["basis"])
            n1,n2=hit["invariant_factors"]
            assert n1%n2==0 and n2%q==0 and n1*n2==r+1-hit["trace"]
            assert hit["trace"]**2<=4*r
            assert 1<=hit["cardinality_candidates"]<=hit["progression_primes_tested"]
            count+=hit["progression_primes_tested"]
            g=fwd["g"]
            n=(r-1)//2
            assert rev["complete"] and rev["g"]==g
            assert rev["fricke_log"]==(-fwd["fricke_reflection"])%n
            assert rev["orbits"]==fwd["fricke_orbits"]
            bins=fwd["plus_bins"]
            assert len(bins)==q and sum(bins)==0
            lifts=[sum((comb((-j)%q,k)%q)*v for j,v in enumerate(bins)) for k in range(3)]
            assert lifts==rev["integer_sums"]
            moments=[s%q for s in lifts]
            assert moments==fwd["inverse_moments"]==rev["moments"] and moments[:2]==[0,0]
            previous,previous_h=r,moments[2]
            attempts.append({"r":r,"h":previous_h})
        assert previous_h!=0
        aq=trace(q)
        result.append({"q":q,"a_q":aq,"reduction":"supersingular" if aq%q==0 else "ordinary",
                       "image":image_witness(q),"smallest_r":r,"g":g,"h":previous_h,
                       "smaller_factor":n2,"progression_primes_through_witness":count,
                       "eligible_attempts":attempts,"sha_primary_order":1})
    for q in (73,97,107):
        row=next(z for z in result if z["q"]==q)
        check=load_rows(f"hasse_{q}.json")
        assert check["q"]==q and check["exclusive_lower"]<1+2*q*q
        assert check["inclusive_upper"]>=row["smallest_r"]
        assert [r for r in check["split_primes"] if r<=row["smallest_r"]]==[h["r"] for h in row["eligible_attempts"]]
    return result


def table(rows):
    header = ["| $q$ | $a_q$ | Smallest $r$ | $g$ | $h_r$ mod $q$ | Image check $(\\ell,d_\\ell)$ |",
              "|---:|---:|---:|---:|---:|:---:|"]
    lines = list(header)
    for row in rows:
        q=row["q"]
        if q==107:
            lines+=["","**Supersingular control outside the requested interval**","",*header]
        label=str(q)+(" †" if q in HIGHLIGHT else "")
        w=row["image"]
        lines.append(f"| {label} | {row['a_q']} | {row['smallest_r']:,} | {row['g']} | {row['h']} | ({w['ell']}, {w['discriminant_mod_q']}) |")
    return "\n".join(lines)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="write the checked JSON and fill a new report's table marker")
    args=parser.parse_args()
    if not __debug__:
        parser.error("Enable Python assertions for all arithmetic checks.")
    rows=certificates()
    record={"curve":"389a1","model":[0,1,1,-2,0],"period":"positive real Neron identity-component period",
            "coordinate":"sigma^-1 - 1, least positive primitive root","rows":rows}
    report=REPORT.read_text(encoding="utf8")
    if args.write:
        CERTIFICATE.write_text(json.dumps(record,indent=2)+"\n",encoding="utf8")
        if "<!-- TABLE -->" in report:
            REPORT.write_text(report.replace("<!-- TABLE -->",table(rows)),encoding="utf8")
    assert load_rows(CERTIFICATE.name)==record
    assert table(rows) in REPORT.read_text(encoding="utf8")
    print(f"Verified {len(PRIMES)} requested witnesses, the supersingular control, and both full moment computations.")


if __name__=="__main__":
    main()
