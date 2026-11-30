"""Recompute the inclusive Cremona census and the two positive BSD examples."""

import argparse
import csv
import hashlib
import io
import json
import math
import subprocess
import urllib.request
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
REV = "6fedd3ab463a70e52061ebc0b04832ad19fd2e01"
BASE = f"https://raw.githubusercontent.com/JohnCremona/ecdata/{REV}"
HASH = {
    "allbsd": "b078b5226d276fbc64289833abfd8430e3f5969c657bc32f94db546e8f96e8fd",
    "allgens": "d4200efe89ce8cb7874040711878fa11f04468e3181e9b8e43fd0f84ae0f1175",
}
TARGETS = [
    ("194040.cu1", [0, 0, 0, -456382227, -3752677112114],
     [["255990", "129052966"], ["618065/16", "385385049/64"]], 4),
    ("53295337.a1", [1, -1, 0, 94, 9], [["0", "3"], ["8", "31"]], 9),
]
FIELDS = ["curve", "conductor", "tamagawa_product", "torsion_order", "components",
          "root_number", "full_real_period", "regulator", "L_derivative_over_2",
          "bsd_quotient"]


def table(kind, cache):
    if cache:
        data = (cache / f"{kind}.txt").read_bytes()
    else:
        with urllib.request.urlopen(f"{BASE}/{kind}/{kind}.00000-09999", timeout=90) as res:
            data = res.read()
    assert hashlib.sha256(data).hexdigest() == HASH[kind], kind
    return [line.split() for line in data.decode("ascii").splitlines()]


def affine(projective):
    x, y, z = map(int, projective.strip("[]").split(":"))
    return [str(Fraction(x, z)), str(Fraction(y, z))]


def gp_list(values):
    if isinstance(values, list):
        return "[" + ",".join(map(gp_list, values)) + "]"
    # Only integers and exact rationals enter the generated GP input.
    return str(Fraction(values))


def run_gp(exe, instructions):
    p = subprocess.run([exe, "-fq", "-s", "256000000"], input=instructions,
                       text=True, capture_output=True, check=True)
    if p.stderr.strip():
        raise RuntimeError(p.stderr)
    return p.stdout.splitlines()


def evaluations(exe, entries, digits):
    lines = [f"default(realprecision,{digits});", "print(version());", """
evaluate(a,v)={
  my(e=ellinit(a), red=ellglobalred(e), t=elltors(e)[1]);
  if(red[2]!=[1,0,0,0] || !vecprod(apply(P->ellisoncurve(e,P),v)), error("model or basis"));
  my(c=if(e.disc>0,2,1), period=c*e.omega[1]);
  my(reg=matdet(ellheightmatrix(e,v)), lead=lfun(e,1,2)/2);
  print(red[1],"|",red[3],"|",t,"|",c,"|",ellrootno(e),"|",period,"|",reg,"|",lead,"|",lead*t^2/(period*reg*red[3]));
};
"""]
    for label, ainvs, points in entries:
        lines.append(f"evaluate({gp_list(ainvs)},{gp_list(points)});")
    version, *raw = run_gp(exe, "\n".join(lines) + "\n")
    assert len(raw) == len(entries)
    result = []
    for (label, _, _), line in zip(entries, raw):
        parts = line.replace(" ", "").split("|")
        record = dict(zip(FIELDS, [label, *parts], strict=True))
        assert record["root_number"] == "1" and Decimal(record["regulator"]) > 0
        result.append(record)
    return json.loads(version), result


def write_json(path, obj):
    path.write_bytes((json.dumps(obj, indent=2) + "\n").encode("ascii"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gp", default="gp")
    p.add_argument("--cache", type=Path, help="optional pinned allbsd.txt and allgens.txt")
    p.add_argument("--out", type=Path, default=HERE)
    opt = p.parse_args()
    opt.out.mkdir(exist_ok=True, parents=True)
    tables = {k: table(k, opt.cache) for k in HASH}
    bounded = [row for row in tables["allbsd"] if int(row[0]) <= 5000]
    rows = [row for row in bounded if int(row[4]) == 2]
    gens = {tuple(row[:3]): row for row in tables["allgens"] if int(row[0]) <= 5000}
    assert len(gens) == len(bounded) == len({tuple(r[:3]) for r in bounded})
    entries = []
    for row in rows:
        g = gens[tuple(row[:3])]
        assert row[:5] == g[:5] and math.prod(json.loads(g[5])) == int(row[5])
        entries.append(("".join(row[:3]), json.loads(row[3]), list(map(affine, g[6:8]))))
    version, numeric = evaluations(opt.gp, entries, 75)
    with localcontext() as ctx:
        ctx.prec = 120
        discrepancies = []
        for row, record in zip(rows, numeric, strict=True):
            assert [record[k] for k in ("conductor", "torsion_order", "tamagawa_product")] == [row[i] for i in (0, 5, 6)]
            # Check normalization and the identification of the table's real columns.
            for key, idx in (("full_real_period", 7), ("L_derivative_over_2", 8), ("regulator", 9)):
                assert abs(Decimal(record[key]) / Decimal(row[idx]) - 1) < Decimal("1e-12")
            discrepancies.append(abs(Decimal(record["bsd_quotient"]) - Decimal(row[-1])))
        max_error = max(discrepancies)
        assert max_error < Decimal("1e-60")
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=FIELDS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(numeric)
    (opt.out / "rank2_through_5000.csv").write_bytes(buf.getvalue().encode("ascii"))
    write_json(opt.out / "census.json", {
        "ecdata_revision": REV, "input_sha256": HASH, "N_min": 1, "N_max": 5000,
        "total_source_rows": len(tables["allbsd"]), "bounded_curves": len(bounded),
        "bounded_rank2_curves": len(rows), "bounded_rank2_classes": len({tuple(r[:2]) for r in rows}),
        "rank2_catalogue_sha_counts": dict(Counter(r[-1] for r in rows)),
        "rank2_torsion_order_counts": dict(Counter(r[5] for r in rows)),
        "gp_version": version, "gp_requested_digits": 75,
        "max_observed_distance_from_catalogue": str(max_error),
        "worst_curve": entries[discrepancies.index(max_error)][0],
    })
    chosen = [item[:3] for item in TARGETS]
    _, lower = evaluations(opt.gp, chosen, 75)
    _, higher = evaluations(opt.gp, chosen, 105)
    results = []
    for low, high, (label, a, v, expected) in zip(lower, higher, TARGETS, strict=True):
        for key in FIELDS[6:]:
            assert abs(Decimal(low[key]) - Decimal(high[key])) < abs(Decimal(high[key])) * Decimal("1e-65")
        assert abs(Decimal(high["bsd_quotient"]) - expected) < Decimal("1e-95")
        gp_input = (f"e=ellinit({gp_list(a)}); v={gp_list(v)};\n"
                    "print(e.disc);print(elltors(e));print(ellglobalred(e));"
                    "print(ellrank(e,0,v));print(ellsaturation(e,v,100));\n")
        extra = run_gp(opt.gp, gp_input)
        assert len(extra) == 5
        results.append(dict(high, ainvs=a, free_generators=v, precision_digits=105,
                            discriminant=int(extra[0]), torsion_GP=extra[1], globalred_GP=extra[2],
                            ellrank_GP=extra[3], saturation_to_100_GP=extra[4]))
    write_json(opt.out / "positive_examples.json", results)
    print(f"{len(rows)} rank-2 curves. Maximum numerical discrepancy {max_error}.")
    for result in results:
        print(result["curve"], result["bsd_quotient"])


if __name__ == "__main__":
    main()
