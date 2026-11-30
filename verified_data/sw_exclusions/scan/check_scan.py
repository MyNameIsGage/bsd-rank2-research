"""Verify the census and recompute exceptions and controls at higher precision."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess

from run_scan import HERE, gp_exact, primes_below


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.environ.get("BSD_GP", "gp"))
    parser.add_argument("--curves", type=Path, default=HERE.parent / "curves.json")
    parser.add_argument("--scan", type=Path, default=HERE / "regulators.csv")
    parser.add_argument("--output", type=Path, default=HERE / "checks.json")
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    curves = json.loads(args.curves.read_bytes())
    with args.scan.open(encoding="utf-8") as src:
        rows = list(csv.DictReader(src))
    primes = primes_below(50000)
    expected_pairs = [(label, p) for label in curves for p in primes]
    if [(r["curve"], int(r["p"])) for r in rows] != expected_pairs:
        raise ValueError("incomplete or unordered prime census")

    # Exercise the fast determinant bound, ordinary anomalous primes, p=3,
    # every positive pair, and an ordinary row above 1000 for each model.
    selected = []
    for label in curves:
        ordinary = [r for r in rows if r["curve"] == label and r["valuation"]]
        chosen = {int(r["p"]) for r in ordinary if int(r["valuation"])>0 or int(r["p"])<=19}
        chosen.add(next(int(r["p"]) for r in ordinary if int(r["p"])>1000))
        anomalous = [int(r["p"]) for r in ordinary if (int(r["ap"])-1)%int(r["p"])==0]
        if anomalous:
            chosen.add(anomalous[0])
            chosen.add(anomalous[-1])
        selected.extend(r for r in ordinary if int(r["p"]) in chosen)

    check_source = r"""
check(E,B,p,a,w,u)={
  my(r=ellpadicregulator(E,p,if(p==3,8,4),B)/log(1+p+O(p^12))^2);
  my(v=valuation(r,p), k=min(padicprec(r,p)-v,2));
  if(k<1 || v!=w,error("canonical valuation mismatch at ",p));
  my(d=lift(Mod(lift(r/p^v),p^k)));
  if(d%p!=u,error("leading digit mismatch at ",p));
  my(ap=-sum(x=0,p-1,kronecker((E.a1*x+E.a3)^2+4*(x^3+E.a2*x^2+E.a4*x+E.a6),p)));
  if(ap!=a,error("point count mismatch at ",p));
  print(p,",",ap,",",v,",",d,",",k);
}
"""
    def check_curve(item):
        label, data = item
        script = [check_source, "print(version());"]
        script.append(f"E=ellinit({gp_exact(data['model'])});B={gp_exact(data['basis'])};")
        for row in selected:
            if row["curve"] == label:
                p, ap, v, d = [int(row[x]) for x in ("p", "ap", "valuation", "leading_digit")]
                script.append(f"iferr(check(E,B,{p},{ap},{v},{d}),e,print(e);quit(1));")
        script.append("quit(0)")
        result = subprocess.run([args.gp, "-fq", "-s", "30000000", "--default",
                                 "parisizemax=1200000000"], text=True, check=False,
                                capture_output=True, input="\n".join(script)+"\n")
        if result.returncode:
            raise RuntimeError(f"{label} {result.stderr[-700:]} {result.stdout[-300:]}")
        return result.stdout.splitlines()

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        batches = list(pool.map(check_curve, curves.items()))
    version = batches[0][0]
    if any(batch[0] != version for batch in batches):
        raise ValueError("inconsistent GP versions")
    numbers = [record for batch in batches for record in batch[1:]]
    if len(numbers) != len(selected):
        raise ValueError("incomplete direct verification")
    checks = []
    for row, line in zip(selected, numbers):
        p, ap, val, unit, k = map(int, line.split(","))
        if p!=int(row["p"]) or ap!=int(row["ap"]):
            raise ValueError("check output differs from input order")
        checks.append(dict(curve=row["curve"], p=p, ap=ap, valuation=val,
                           unit_residue=unit, relative_digits=k))
    counts = Counter(r["valuation"] for r in rows if r["valuation"])
    receipt = {
        "pari_version": json.loads(version),
        "curve_catalog_sha256": hashlib.sha256(args.curves.read_bytes()).hexdigest(),
        "regulator_csv_sha256_lf": hashlib.sha256(args.scan.read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
        "curve_count":len(curves), "primes_per_curve":len(primes), "rows":len(rows),
        "prime_bound_exclusive":50000,
        "method_counts":dict(sorted(Counter(r["method"] for r in rows).items())),
        "odd_ordinary_valuation_counts":dict(sorted(counts.items(), key=lambda x:int(x[0]))),
        "direct_check_count":len(checks), "direct_checks":checks,
    }
    args.output.write_text(json.dumps(receipt, indent=2)+"\n", encoding="utf-8")
    print(f"Checked {len(rows)} enumerated rows and {len(checks)} selected direct regulators and point counts.")


if __name__ == "__main__":
    main()
