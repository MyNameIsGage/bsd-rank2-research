"""Independent audit checks of the 389a1 regulator census (Claude, 2026-11-30).

Own code throughout. The project's census table ../uniformity_lemma/census/regulators.csv is
read only as DATA to compare against; none of its scripts are opened or run.

  (1) full range 5 <= q <= 10^6: a_q by PARI ellap, reduction-type counts, comparison of every
      a_q and reduction label with the project table;
  (2) sampled q: PARI ellpadicregulator (an algorithm independent of the project's Cartier /
      sigma-function kernel) on the basis P=(0,0), Q=(1,0); R_gamma = R_PARI / log_q(1+q)^2;
      valuation and R_gamma mod q^2 compared with the project's R_scaled column;
  (3) sampled q: own Cartier computation A=[x^(q-1)] f^j, B=[x^(q-2)] f^j, e = 4 + 12B/A,
      theta E2 = (e^2 - 112)/12, compared with the project's E2 column; A == a_q mod q.

Usage: python audit_census.py --gp PATH [--workers 24]
"""
import argparse, csv, json, os, random, subprocess
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.join(HERE, "..", "uniformity_lemma", "census", "regulators.csv")


STACK = ["3000000000"]


def gp(gpbin, script, timeout=None):
    p = subprocess.run([gpbin, "-q", "-D", "parisizemax=" + STACK[0]], input=script,
                       capture_output=True, text=True, timeout=timeout)
    return p.stdout + p.stderr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gp", required=True)
    ap.add_argument("--workers", type=int, default=24)
    ap.add_argument("--retry", action="store_true", help="recompute only the sampled q that errored in audit_census.json")
    ap.add_argument("--only", default="", help="with --retry: comma-separated subset of the errored q to recompute")
    ap.add_argument("--stack", default="3000000000", help="PARI parisizemax for each gp process")
    a = ap.parse_args()
    STACK[0] = a.stack

    # (1) full-range traces, split into blocks
    blocks = [(lo, min(lo + 50000 - 1, 10**6)) for lo in range(5, 10**6 + 1, 50000)]

    def traces(b):
        s = ('E = ellinit([0,1,1,-2,0]);\n'
             f'forprime(q = {b[0]}, {b[1]}, if(q < 5, next); print("T;", q, ";", ellap(E, q)));\n')
        out = gp(a.gp, s)
        return [tuple(map(int, l[2:].split(";"))) for l in out.splitlines() if l.startswith("T;")]

    with ThreadPoolExecutor(a.workers) as ex:
        tr = sorted(x for blk in ex.map(traces, blocks) for x in blk)
    mine = {}
    for q, aq in tr:
        if q == 389:
            t = "split_multiplicative"
        elif aq % q == 0:
            t = "supersingular"
        elif (aq - 1) % q == 0:
            t = "ordinary_anomalous"
        else:
            t = "ordinary"
        mine[q] = (aq, t)
    counts = {}
    for q, (aq, t) in mine.items():
        counts[t] = counts.get(t, 0) + 1
    hi = {t: sum(1 for q, (aq, tt) in mine.items() if q > 200000 and tt == t) for t in set(counts)}

    proj = {}
    with open(PROJ) as fh:
        for row in csv.DictReader(fh):
            proj[int(row["q"])] = row
    mism_aq = [q for q in mine if q not in proj or int(proj[q]["a_q"]) != mine[q][0]]
    missing = [q for q in proj if q not in mine]
    proj_types = {}
    for q, row in proj.items():
        proj_types[row["reduction"]] = proj_types.get(row["reduction"], 0) + 1
    proj_val_pos = sorted(q for q, row in proj.items() if row["valuation"] not in ("", None) and row["reduction"].startswith("ordinary") and int(row["valuation"]) >= 1)

    # (2)+(3) sampled primes
    ordinary = sorted(q for q, (aq, t) in mine.items() if t == "ordinary")
    anomalous = sorted(q for q, (aq, t) in mine.items() if t == "ordinary_anomalous")
    rng = random.Random(20261130)
    sample = sorted(set([q for q in ordinary if q < 3000] + [16231, 839, 2383, 18089] + anomalous
                        + rng.sample([q for q in ordinary if 3000 < q <= 200000], 60)
                        + rng.sample([q for q in ordinary if q > 200000], 40)))

    def reg(q):
        cart = 'cart = 0;' if q > 300000 else (
            f'my(j = ({q}-1)/2, f = Mod(1,{q})*(x^3 + x^2 - 2*x + 1/4), F = f^j, A = polcoef(F, {q}-1), B = polcoef(F, {q}-2));'
            f'cart = [lift(A), lift(B), lift(4 + 12*B/A), lift(((4 + 12*B/A)^2 - 112)/12)];')
        s = ('E = ellinit([0,1,1,-2,0]); V = [[0,0],[1,0]];\n'
             f'{{q = {q}; R = ellpadicregulator(E, q, 4, V); L = log(1 + q + O(q^6)); X = R / L^2; v = valuation(X, q);\n'
             f'{cart}\n'
             'print("R;", q, ";", v, ";", lift(Mod(truncate(X / q^v), q^2)), ";", if(v >= 0, lift(Mod(truncate(X), q^2)), -1), ";", cart)}\n')
        out = gp(a.gp, s)
        for l in out.splitlines():
            if l.startswith("R;"):
                f = l[2:].split(";")
                return dict(q=int(f[0]), val=int(f[1]), unit_mod_q2=int(f[2]), R_mod_q2=int(f[3]), cartier=f[4])
        return dict(q=q, error=out[-500:])

    prev_ok = []
    prev_err = []
    if a.retry:
        old = json.load(open(os.path.join(HERE, "audit_census.json")))
        sample = sorted(e["q"] for e in old["sampled"]["errors"])
        if a.only:
            keep = {int(x) for x in a.only.split(",")}
            prev_err = [e for e in old["sampled"]["errors"] if e["q"] not in keep]
            sample = [q for q in sample if q in keep]
        prev_ok = old["rows"]
    with ThreadPoolExecutor(a.workers) as ex:
        regs = list(ex.map(reg, sorted(sample, key=lambda q: -q)))
    regs.sort(key=lambda d: d["q"])

    cmp_rows, bad = [], []
    for d in regs:
        if "error" in d:
            bad.append(d); continue
        q = d["q"]; row = proj[q]
        pv = int(row["valuation"]) if row["valuation"] else None
        typ = mine[q][1]
        rec = dict(q=q, type=typ, val_pari=d["val"], val_project=pv)
        if typ == "ordinary" and d["val"] == 0:
            rec["R_mod_q2_pari"] = d["R_mod_q2"]
            rec["R_scaled_project"] = int(row["R_scaled"])
            rec["first_digit_agree"] = (d["R_mod_q2"] % q) == (int(row["R_scaled"]) % q)
            rec["two_digits_agree"] = d["R_mod_q2"] == int(row["R_scaled"]) % (q * q)
        if d["cartier"].strip() not in ("0", ""):
            A, B, e, th = [int(x) for x in d["cartier"].strip("[] ").split(",")]
            rec.update(A=A, A_eq_aq=(A - mine[q][0]) % q == 0, E2=e, thetaE2=th,
                       E2_project=int(row["E2_mod_q"]) if row["E2_mod_q"] else None)
        cmp_rows.append(rec)
    cmp_rows = sorted(prev_ok + cmp_rows, key=lambda r: r["q"])

    out = dict(
        full_range=dict(primes=len(mine), counts=counts, counts_above_200000=hi,
                        aq_mismatches_vs_project=mism_aq[:50], n_aq_mismatches=len(mism_aq),
                        project_rows_missing_here=missing[:50], project_reduction_counts=proj_types,
                        project_positive_valuation_ordinary=proj_val_pos),
        sampled=dict(n=len(cmp_rows), errors=prev_err + bad,
                     val_agree=sum(r["val_pari"] == r["val_project"] for r in cmp_rows),
                     ordinary_unit_rows=sum("first_digit_agree" in r for r in cmp_rows),
                     first_digit_agree=sum(r.get("first_digit_agree", False) for r in cmp_rows),
                     two_digits_agree=sum(r.get("two_digits_agree", False) for r in cmp_rows),
                     cartier_rows=sum("E2" in r for r in cmp_rows),
                     A_eq_aq=sum(r.get("A_eq_aq", False) for r in cmp_rows),
                     E2_agree=sum(r.get("E2") == r.get("E2_project") for r in cmp_rows if "E2" in r),
                     E2_zero=[r["q"] for r in cmp_rows if r.get("E2") == 0],
                     thetaE2_zero=[r["q"] for r in cmp_rows if r.get("thetaE2") == 0],
                     anomalous_valuations=sorted({r["val_pari"] for r in cmp_rows if r["type"] == "ordinary_anomalous"}),
                     positive_valuation=[r["q"] for r in cmp_rows if r["val_pari"] >= 1]),
        rows=cmp_rows)
    with open(os.path.join(HERE, "audit_census.json"), "w", newline="\n") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: out[k] for k in ("full_range", "sampled")}, indent=1))


if __name__ == "__main__":
    main()
