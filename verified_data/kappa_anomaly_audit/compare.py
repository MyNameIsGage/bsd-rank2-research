"""Receipt for the kappa cross-audit ([CLAUDE]).

Reads this directory's own GP output (all_p24.log, produced by run_all.gp) and checks
every claim in-house; then, separately, compares with Astra's committed CSVs.

Usage: python -B compare.py <path to codex-track experiments/anomalous_kappa_anomaly>
"""
import csv, re, sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
COLS = "lab N p m r tam vR vK vc6 split dk hm prop dreg c ae Ku Ru kd tc es".split()


def load():
    rows = []
    for line in open(HERE / "all_p24.log"):
        if line.startswith('["'):
            vals = eval(line[: line.rindex("]") + 1].replace('"-"', "None").replace('"inf"', "None"))
            rows.append(dict(zip(COLS, vals)))
    errs = [l.strip() for l in open(HERE / "all_p24.log") if " ERROR " in l]
    return rows, errs


def main(astra_dir):
    rows, errs = load()
    print("eligible rows:", len(rows), "| skipped:", len(errs),
          "| skip reasons:", dict(Counter("p | Tam" if "p | Tam" in e else e for e in errs)))
    # conductor equals label prefix
    badN = [r["lab"] for r in rows if int(re.match(r"\d+", r["lab"]).group()) != r["N"]]
    print("conductor != label prefix:", len(badN), badN[:5])
    # internal consistency
    print("own-vs-PARI kappa digits min:", min(r["dk"] for r in rows),
          "| H=-zz^T all:", all(r["hm"] for r in rows), "| G0-Gc || zz^T all:", all(r["prop"] for r in rows),
          "| regulator rel. digits min:", min(r["dreg"] for r in rows))
    print("first-column lemma Ae1=cw fails:", sum(not r["ae"] for r in rows), "| c==0:", sum(r["c"] == 0 for r in rows))
    crit = [r for r in rows if (r["vK"] >= 1) != (r["vR"] >= -1 or r["split"] == 1)]
    print("criterion failures:", len(crit))
    o10 = [r for r in rows if r["m"] == 10]
    vc = lambda r: 99 if r["vc6"] is None else r["vc6"]
    print("order-10 rows:", len(o10), "| unit kappa:", sum(r["vK"] == 0 for r in o10),
          "| truncated-formula failures:", sum(min(2, r["vK"]) != min(2, r["vR"] + 2 + vc(r) - 1) for r in o10),
          "| split<=>25|c6 failures:", sum(r["split"] != (vc(r) >= 2) for r in o10),
          "| untruncated failures:", sorted(r["lab"] for r in o10 if r["vK"] != r["vR"] + 2 + vc(r) - 1))
    a = b = c3 = f = 0
    for r in o10:
        vd, kd, tc = r["vR"] + 2, r["kd"], r["tc"]
        if vd == 0 and not r["split"]:
            a += 1; f += kd % 5 != tc % 5
        elif vd == 0:
            b += 1; f += kd != tc
        elif vd == 1:
            c3 += 1; f += isinstance(kd, str) or kd % 5 != tc % 5
    print(f"residue tests: d unit nonsplit mod 5: {a} | d unit split mod 25: {b} | v(d)=1 mod 25: {c3} | failures: {f}")
    T = Counter(("Rlow" if r["vR"] == -2 else "Rhigh") + ("_Kunit" if r["vK"] == 0 else "_Kdiv") for r in rows)
    print("totals:", dict(sorted(T.items())), "| local torsion:", sum(r["split"] for r in rows),
          "| torsion & v(d)>=1:", sum(r["split"] and r["vR"] >= -1 for r in rows),
          "| ranks:", dict(Counter(r["r"] for r in rows)))
    # comparison with Astra (read only now)
    A = {}
    for fn in ("sweep.csv", "holdout.csv"):
        for x in csv.DictReader(open(Path(astra_dir) / fn)):
            A[(x["curve"], int(x["p"]))] = x
    same = diff = 0
    ratio = Counter()
    for r in rows:
        x = A.get((r["lab"], r["p"]))
        if x is None:
            print("not in Astra CSV:", r["lab"]); continue
        mine = (r["vR"], r["vK"], r["Ku"], r["Ru"], r["split"])
        theirs = tuple(int(x[k]) for k in ("vR", "vK", "Kunit", "Runit", "split"))
        if mine == theirs: same += 1
        else: diff += 1; print("MISMATCH", r["lab"], mine, theirs)
        ratio[r["c"] * pow(int(x["c"]), -1, r["p"]) % r["p"]] += 1
    print("Astra rows:", len(A), "| invariant match:", same, "| mismatch:", diff)
    print("c_mine/c_astra mod p distribution:", dict(sorted(ratio.items())))


if __name__ == "__main__":
    main(sys.argv[1])
