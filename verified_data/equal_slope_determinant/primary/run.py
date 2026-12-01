"""Run one preregistered, bounded PARI/GP probe and persist even a failed run."""
import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent
COLS = ("prime", "order", "root", "p", "q", "tate", "reduced_pairing")


def analyse(q, locals_, pairs):
    lookup = {r[0]: r for r in locals_}
    results = []
    weights = {"det": [], "det2": [], "tate_det2": [], "inverse_tate_det2": [],
               "tate_times_order_cofactor_det2": [], "tate_over_order_cofactor_det2": []}
    nonzero = {}
    equal = []
    for l, t, total, delta in pairs:
        A, B = lookup[l], lookup[t]
        det = (A[3] * B[4] - A[4] * B[3]) % q
        sq = det * det % q
        u = A[5] * B[5] % q
        k = (A[1] // q) * (B[1] // q) % q
        pred = [det, sq, u*sq, pow(u,-1,q)*sq, u*k*sq, u*pow(k,-1,q)*sq]
        ratios = {}
        for key, val in zip(weights, pred):
            if val % q:
                ratio = delta * pow(val, -1, q) % q
                weights[key].append(ratio)
                ratios[key] = ratio
        if det:
            nonzero[l,t] = ratios["det2"]
        else:
            equal.append([l,t,delta])
        results.append(dict(l=l,t=t,mixed_integer=total,delta=delta,det=det,ratios=ratios))
    tetrads = []
    for i,j,k,l in itertools.combinations(sorted(lookup),4):
        products = []
        for edge1,edge2 in [((i,j),(k,l)),((i,k),(j,l)),((i,l),(j,k))]:
            if edge1 in nonzero and edge2 in nonzero:
                products.append(nonzero[edge1]*nonzero[edge2] % q)
        if len(products)>1:
            tetrads.append(dict(indices=[i,j,k,l],products=products,
                                 agree=len(set(products))==1))
    return dict(local_columns=COLS,local=locals_,pairs=results,
                distinct_ratios={key:sorted(set(v)) for key,v in weights.items()},
                equal_slope_controls=equal,tetrads=tetrads)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("label")
    ap.add_argument("q", type=int)
    ap.add_argument("count", type=int)
    ap.add_argument("--gp", required=True)
    args = ap.parse_args()
    plan = HERE / (args.label + "-plan.md")
    if not plan.exists():
        raise SystemExit("preregistration file missing")
    receipt = {"plan": plan.name, "q":args.q, "count":args.count, "timeout_seconds":76,
               "sha256":{p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in [plan, HERE / "primary.gp", Path(__file__)]}}
    env = {**os.environ, "PROBE_Q":str(args.q), "PROBE_COUNT":str(args.count), "PROBE_MODE":"direct"}
    start = time.monotonic()
    out, err = "", ""
    try:
        proc = subprocess.run([args.gp,"-fq","-s","192M",str(HERE/"primary.gp")],
                              capture_output=True, text=True, env=env, timeout=76)
        out, err = proc.stdout, proc.stderr
        if proc.returncode or "***" in err or not out.rstrip().endswith("done"):
            raise RuntimeError(f"GP incomplete, exit {proc.returncode}")
        lines = out.splitlines()
        parts = lambda prefix: [json.loads(x.split(" ",1)[1]) for x in lines if x.startswith(prefix+" ")]
        rows = parts("pair")
        if len(rows) != args.count*(args.count-1)//2:
            raise ValueError("incomplete pair list")
        receipt.update(analyse(args.q, parts("local"), rows))
        receipt.update(status="complete",gp_version=parts("version")[0])
    except subprocess.TimeoutExpired as exc:
        out = (exc.stdout or b"").decode(errors="replace")
        err = (exc.stderr or b"").decode(errors="replace")
        receipt.update(status="timeout")
    except Exception as exc:
        receipt.update(status="failure", error=str(exc))
    receipt["elapsed_seconds"] = round(time.monotonic()-start,3)
    (HERE / (args.label + "-gp.txt")).write_text(out+err, encoding="utf-8")
    (HERE / (args.label + "-receipt.json")).write_text(json.dumps(receipt, indent=2)+"\n", encoding="ascii")
    print(receipt["status"], receipt["elapsed_seconds"], receipt.get("distinct_ratios"),
          receipt.get("equal_slope_controls"), out[-180:],err[-250:])
    raise SystemExit(receipt["status"]!="complete")

if __name__ == "__main__":
    main()
