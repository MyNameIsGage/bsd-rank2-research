"""Second implementation of h_r: PARI msfromell/mseval (h_pari.gp) against the CSV rows
produced by implementation B (own Manin table + own continued-fraction sum).
Compares the integer H and all q bins exactly.  Scale s = 1 (PARI's xp is in Omega_0 units;
verified numerically by pari_scale in this same run and recorded).

Usage: python check_h_pari.py ROWS.csv --curve a1 a2 a3 a4 a6 --q 7 --out OUT.csv
       [--only r1 r2 ...] [--workers 4] --gp GP
"""
import argparse, csv, json, subprocess, os
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))


def job(args):
    gp, ainv, q, r, g = args
    code = (f'read("h_pari.gp");default(realprecision,38);E=ellinit({ainv});[M,xp]=msfromell(E,1);'
            f'sc=pari_scale(E,M,xp);print(sc);print(hpari(E,M,xp,1,{q},{r},{g}));')
    out = subprocess.run([gp, "-q", "-f", "-D", "parisizemax=1000000000"], input=code,
                         capture_output=True, text=True, cwd=HERE)
    lines = [l for l in out.stdout.splitlines() if l.strip() and "***" not in l]
    sc = lines[0]
    H, B = json.loads(lines[1].replace(" ", ""))[0], json.loads(lines[1].replace(" ", ""))[1]
    smax = max(abs(float(x) - 1) for x in sc.strip("[]").split(","))
    return r, g, H, B, smax


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rows")
    ap.add_argument("--curve", nargs=5, type=int, required=True)
    ap.add_argument("--q", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", nargs="*", type=int)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--gp", required=True)
    a = ap.parse_args()
    rows = {int(d["r"]): d for d in csv.DictReader(open(a.rows))}
    rs = sorted(rows) if not a.only else [r for r in a.only if r in rows]
    ainv = str(a.curve).replace(" ", "")
    with Pool(a.workers) as pool, open(a.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["r", "g", "H_pari", "H_own", "bins_equal", "H_equal", "pari_scale_max_dev_from_1"])
        for r, g, H, B, smax in pool.imap_unordered(job, [(a.gp, ainv, a.q, r, int(rows[r]["g"])) for r in rs]):
            own = rows[r]
            eqb = B == json.loads(own["bins"])
            eqh = H == int(own["H"])
            w.writerow([r, g, H, own["H"], int(eqb), int(eqh), f"{smax:.3e}"]); fh.flush()
            print(r, H, own["H"], eqb, eqh, flush=True)


if __name__ == "__main__":
    main()
