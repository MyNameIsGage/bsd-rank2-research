"""Driver for the blind split-prime test (Claude, 2026-11-30).

Usage:
  python run_split.py --gp PATH_TO_GP --name A1325 --curve 0 1 1 -8 -6 --P -2 2 --Q 8 22 \
      --q 7 --rmax 6000000 --workers 16 --const 1

Steps: (1) one gp process lists every eligible r <= rmax (splitlib.gp:eligible);
(2) rows are dealt round-robin to worker gp processes, each computing g, w (division points +
Weil pairing), w^2 (Tate pairings), the seven exact bins S_j and H_r; worker 0 also runs the
period calibration; (3) results are written to <name>_rows.csv and <name>_summary.json.
Uses only splitlib.gp in this directory.
"""
import argparse, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))


def gp_run(gp, script, timeout=None):
    p = subprocess.run([gp, "-q", "-D", "parisizemax=3000000000", "-D", "realprecision=40"],
                       input=script, capture_output=True, text=True, cwd=HERE, timeout=timeout)
    return p.stdout + p.stderr


def frac(s):
    s = s.strip()
    return Fraction(s) if s else Fraction(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gp", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--curve", nargs=5, required=True)
    ap.add_argument("--P", nargs=2, required=True)
    ap.add_argument("--Q", nargs=2, required=True)
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--rmin", type=int, default=1)
    ap.add_argument("--rmax", type=int, required=True)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--const", type=int, required=True, help="pre-registered constant mod q")
    ap.add_argument("--tate-only", action="store_true", help="skip division points (large q); w^2 from Tate pairings only")
    a = ap.parse_args()
    q = a.q
    curve = "[" + ",".join(a.curve) + "]"
    P = "[" + ",".join(a.P) + "]"
    Q = "[" + ",".join(a.Q) + "]"
    head = f'read("splitlib.gp"); E = ellinit({curve}); P = {P}; Q = {Q}; q = {q};\n' \
           f'if(!ellisoncurve(E, P) || !ellisoncurve(E, Q), error("points not on curve"));\n'

    t0 = time.time()
    out = gp_run(a.gp, head + f'print("ELIG;", eligible(E, q, {a.rmin}, {a.rmax}));\n')
    line = [l for l in out.splitlines() if l.startswith("ELIG;")]
    if not line:
        sys.exit("eligible scan failed:\n" + out)
    rs = [int(x) for x in line[0][5:].strip("[] \n").split(",") if x.strip()]
    print(f"{a.name}: {len(rs)} eligible r <= {a.rmax} ({time.time()-t0:.1f}s): {rs}", flush=True)

    chunks = [rs[i::a.workers] for i in range(a.workers)]
    rowcode = (
        'M0 = msfromell(E, 1); M = M0[1]; xp = M0[2];\n'
        '{CAL}'
        '{foreach(RS, r, g = leastprimroot(r); wa = WA; wb = w2_tate(E, r, q, P, Q, g);\n'
        '  S = hbins(M, xp, r, q, g); H = Hfrombins(S, q);\n'
        '  print("ROW;", r, ";", g, ";", wa, ";", wb[1], ";", wb[2], ";", wb[3], ";", H, ";", '
        'lift(Mod(numerator(H), q) / Mod(denominator(H), q)), ";", S, ";", vecsum(S)))}\n')

    def work(i):
        if not chunks[i]:
            return ""
        cal = 'print("CAL;", calib(E, M, xp, 30));\n' if i == 0 else ""
        wa = "-1" if a.tate_only else "w_division(E, r, q, P, Q, g)"
        s = head + "RS = " + str(chunks[i]).replace(" ", "") + ";\n" + rowcode.replace("{CAL}", cal).replace("WA", wa)
        return gp_run(a.gp, s)

    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        outs = list(ex.map(work, range(a.workers)))

    rows, cal, errors = [], None, []
    for o in outs:
        for l in o.splitlines():
            if l.startswith("ROW;"):
                f = l[4:].split(";")
                r, g, wa, wb2 = int(f[0]), int(f[1]), int(f[2]), int(f[3])
                H = frac(f[6]); h = int(f[7])
                bins = [str(x).strip() for x in f[8].strip("[]").split(",")]
                rows.append(dict(r=r, g=g, w=wa, w2_division=(wa * wa) % q if wa >= 0 else wb2, w2_tate=wb2,
                                 tate_coords=f[4], group=f[5], H=str(H), h=h, bins=bins,
                                 bin_sum=f[9].strip()))
            elif l.startswith("CAL;"):
                cal = l[4:]
            elif "***" in l and "Warning" not in l:
                errors.append(l)
    rows.sort(key=lambda d: d["r"])
    for d in rows:
        w2 = d["w2_division"]
        d["independent"] = w2 != 0
        d["ratio"] = (d["h"] * pow(w2, -1, q)) % q if w2 else None
        d["pass"] = (d["ratio"] == a.const) if w2 else (d["h"] == 0)
        d["w2_methods_agree"] = d["w2_division"] == d["w2_tate"]

    csvp = os.path.join(HERE, f"{a.name}_rows.csv")
    with open(csvp, "w", newline="\n") as fh:
        fh.write("r,g,w,w2_division,w2_tate,independent,H,h,ratio,pass,bins\n")
        for d in rows:
            fh.write(f'{d["r"]},{d["g"]},{d["w"]},{d["w2_division"]},{d["w2_tate"]},{int(d["independent"])},'
                     f'{d["H"]},{d["h"]},{"" if d["ratio"] is None else d["ratio"]},{int(d["pass"])},'
                     f'"{" ".join(d["bins"])}"\n')
    ind = [d for d in rows if d["independent"]]
    dep = [d for d in rows if not d["independent"]]
    summ = dict(name=a.name, curve=a.curve, P=a.P, Q=a.Q, q=q, rmax=a.rmax, const=a.const,
                eligible=len(rows), expected_eligible_listed=len(rs),
                independent=len(ind), independent_pass=sum(d["pass"] for d in ind),
                ratios_observed=sorted({d["ratio"] for d in ind}),
                dependent=len(dep), dependent_h_zero=sum(d["pass"] for d in dep),
                w2_methods_agree=sum(d["w2_methods_agree"] for d in rows),
                bin_sums_zero=sum(d["bin_sum"] == "0" for d in rows),
                calibration=cal, errors=errors, seconds=round(time.time() - t0, 1), rows=rows)
    with open(os.path.join(HERE, f"{a.name}_summary.json"), "w", newline="\n") as fh:
        json.dump(summ, fh, indent=1)
    print(json.dumps({k: v for k, v in summ.items() if k not in ("rows", "calibration")}, indent=1))


if __name__ == "__main__":
    main()
