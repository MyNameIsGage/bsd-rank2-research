"""Recompute complete eligible-prime lists and all signed bins used in the tests."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
OLD = DATA / "refined_mt" / "389"
sys.path.insert(0, str(DATA / "mt_sweep"))
sys.path.insert(0, str(DATA / "uniformity_wall" / "ratio"))
from moment_bins_gpu import OpenCL, checked, forward_bins, table_edges
from gpu_moment import compute as inverse_moments, table as inverse_table
from ratios import raw_pairings, kummer
from split_verify import verify

BOUNDS = {5: 1188601, 7: 5668027, 11: 38476307, 13: 118980733,
          17: 200000000, 19: 200000000, 23: 200000000,
          29: 2000000000, 31: 2000000000, 37: 2000000000,
          41: 2000000000, 43: 2000000000}


def old_rows(q, name):
    path = OLD / f"{name}-{q}.jsonl"
    return [json.loads(line) for line in path.read_bytes().splitlines()]


def scan(gp, q):
    program = ((OLD / "scan.gp").read_text(encoding="utf8")
               + (HERE / "through.gp").read_text(encoding="ascii")
               + f"\niferr(through({q},{BOUNDS[q]}),e,print(e);quit(1));\nquit(0)\n")
    run = subprocess.run([gp, "-fq", "-s", "128M"], input=program,
                         capture_output=True, text=True, check=True)
    if run.stderr.strip():
        raise RuntimeError(run.stderr)
    lines = [json.loads(line) for line in run.stdout.splitlines()]
    progression, order_candidates, split = lines.pop()
    assert split == len(lines)
    rows = []
    for r, trace, group, g, (T, U, columns, w) in lines:
        verify(q, r, [T, U])
        _, weil, tate = raw_pairings(q, r, [T, U])
        _, d, cols, w2 = kummer(q, r, g, weil, tate)
        assert [d, cols, w2] == [1, columns, w]
        rows.append(dict(r=r, trace=trace, group=group, g=g, T=T, U=U,
                         columns=columns, w=w))
    if q <= 13:
        old = old_rows(q, "arithmetic")
        assert len(old) == len(rows)
        for archived, fresh in zip(old, rows):
            assert all(archived[k] == v for k, v in fresh.items())
        assert progression == old[-1]["progression_primes"]
        assert order_candidates == old[-1]["order_candidates"]
    print(f"q={q}, {progression} progression primes, {split} split", flush=True)
    return dict(q=q, X=BOUNDS[q], progression=progression, order_candidates=order_candidates, rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.environ.get("BSD_GP", "gp"))
    parser.add_argument("--write", action="store_true", help="write instead of comparing the receipt")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    with ThreadPoolExecutor(max_workers=3) as pool:
        blocks = list(pool.map(lambda q: scan(args.gp, q), BOUNDS))
    cl = OpenCL(DATA / "mt_sweep" / "moment_bins.cl")
    edges = cl.buffer(bytes(table_edges()), readonly=True)
    other = OpenCL(DATA / "mt_sweep" / "gpu_moment.cl")
    inverse_edges = other.buffer(inverse_table(), readonly=True)
    try:
        for block in blocks:
            q = block["q"]
            old = {r["r"]: r for r in old_rows(q, "moments")} if q <= 13 else {}
            for row in block["rows"]:
                r = row["r"]
                fresh = forward_bins(cl, edges, q, r)
                assert fresh["g"] == row["g"]
                bins = fresh["plus_bins"]
                if old:
                    assert bins == old[r]["bins"]
                else:
                    # The reverse-path kernel uses log_g(389) modulo signs.
                    half = (r - 1) // 2
                    reflection = -fresh["fricke_reflection"] % half
                    assert pow(row["g"], reflection, r) in (389, r - 389)
                    inverse = inverse_moments(other, inverse_edges, q, r, row["g"], reflection)
                    assert inverse["complete"] and inverse["moments"] == fresh["inverse_moments"]
                    row["inverse_check"] = inverse["integer_sums"]
                row["bins"] = bins
    finally:
        checked(cl.release(edges))
        checked(other.release(inverse_edges))
    version = subprocess.run([args.gp, "--version-short"], capture_output=True, text=True, check=True)
    receipt = dict(model=[0,1,1,-2,0], basis=[[0,0],[1,0]], gp=(version.stdout+version.stderr).strip(),
                   scans=blocks)
    out = HERE / "split_bins.json"
    if args.write:
        out.write_text(json.dumps(receipt, indent=2)+"\n", encoding="ascii")
    else:
        assert receipt == json.loads(out.read_bytes())
    print(f"Checked {sum(len(b['rows']) for b in blocks)} eligible primes with {cl.name}.")


if __name__ == "__main__":
    main()
