"""Driver: eligibility scan, w_r (method A, wdiv.gp) and h_r (implementation B, hsum.py)
for one curve and coefficient prime.  Rows are written to CSV as they finish.
Nothing from verified_data/ outside this directory is used.

Usage:
  python run_rows.py --curve 0 1 1 -2 0 --P 0 0 --Q 1 0 --q 7 --table manin_389a1.json \
      --scan LO HI --out rows.csv [--rlist r1 r2 ...] --workers 28 --gp GP
"""
import argparse, json, os, subprocess, sys, time, csv
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
GP = None
ARGS = None
TABLE = None


def gp_run(code, gp):
    out = subprocess.run([gp, "-q", "-f", "-D", "parisizemax=1000000000", "-D", "parisize=64000000"],
                         input='read("wdiv.gp");\n' + code + "\n",
                         capture_output=True, text=True, cwd=HERE)
    errs = [l for l in (out.stdout + out.stderr).splitlines() if "***" in l and "Warning" not in l]
    if out.returncode != 0 or errs:
        raise RuntimeError(out.stdout + out.stderr)
    return "\n".join(l for l in out.stdout.splitlines() if "***" not in l)


def scan_chunk(args):
    lo, hi, ainv, q, gp = args
    s = gp_run(f"print(eligible({ainv},{q},{lo},{hi}))", gp)
    return json.loads(s.strip())


def init_worker(table_path):
    global TABLE
    from hsum_general import load_table
    TABLE = load_table(table_path)


def row(args):
    r, ainv, P, Q, q, gp = args
    from hsum_general import ray_bins
    t0 = time.time()
    s = gp_run(f"print(wrow({ainv},[{P},{Q}],{q},{r}))", gp)
    W = json.loads(s.strip())
    t1 = time.time()
    rr, g, d1, d2, w, depdet, uP, uQ, degs, dl = W
    ps, T2, inv = TABLE
    H, B = ray_bins(q, r, g, ps, T2, inv)
    t2 = time.time()
    h = H % q
    ratio = (h * pow(w * w, -1, q)) % q if w % q else ""
    return dict(r=r, g=g, d1=d1, d2=d2, w=w, w2=(w * w) % q, H=H, h=h, ratio=ratio,
                independent_by_group_dlog=int(depdet != 0), dep_det=depdet,
                uP=json.dumps(uP), uQ=json.dumps(uQ), field_degrees=json.dumps(degs),
                dlog_coords=json.dumps(dl), bins=json.dumps(B), sum_bins=sum(B),
                t_w=round(t1 - t0, 3), t_h=round(t2 - t1, 3))


FIELDS = ["r", "g", "d1", "d2", "w", "w2", "H", "h", "ratio", "independent_by_group_dlog", "dep_det",
          "uP", "uQ", "field_degrees", "dlog_coords", "bins", "sum_bins", "t_w", "t_h"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--curve", nargs=5, type=int, required=True)
    ap.add_argument("--P", nargs=2, required=True)
    ap.add_argument("--Q", nargs=2, required=True)
    ap.add_argument("--q", type=int, required=True)
    ap.add_argument("--table", required=True)
    ap.add_argument("--scan", nargs=2, type=int)
    ap.add_argument("--chunk", type=int, default=5_000_000)
    ap.add_argument("--rlist", nargs="*", type=int)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--gp", required=True)
    a = ap.parse_args()
    ainv = str(a.curve).replace(" ", "")
    P = "[" + ",".join(a.P) + "]"
    Q = "[" + ",".join(a.Q) + "]"
    rs = list(a.rlist or [])
    t0 = time.time()
    if a.scan:
        lo, hi = a.scan
        chunks = [(x, min(x + a.chunk - 1, hi), ainv, a.q, a.gp) for x in range(lo, hi + 1, a.chunk)]
        with Pool(a.workers) as pool:
            for lst in pool.imap(scan_chunk, chunks):
                rs.extend(lst)
        print(f"scan [{lo},{hi}] found {len(rs)} eligible in {time.time()-t0:.1f}s", flush=True)
        with open(a.out + ".eligible.json", "w") as fh:
            json.dump({"curve": a.curve, "q": a.q, "range": [lo, hi], "eligible": rs}, fh)
    rs = sorted(set(rs))
    new = not os.path.exists(a.out)
    done = set()
    if not new:
        with open(a.out) as fh:
            done = {int(d["r"]) for d in csv.DictReader(fh)}
    todo = [r for r in rs if r not in done]
    with open(a.out, "a", newline="") as fh, Pool(a.workers, initializer=init_worker, initargs=(a.table,)) as pool:
        wr = csv.DictWriter(fh, fieldnames=FIELDS)
        if new:
            wr.writeheader()
        for res in pool.imap_unordered(row, [(r, ainv, P, Q, a.q, a.gp) for r in todo]):
            wr.writerow(res); fh.flush()
            print(res["r"], res["g"], res["w"], res["h"], res["ratio"], res["independent_by_group_dlog"],
                  f"tw={res['t_w']} th={res['t_h']}", flush=True)
    print(f"done in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
