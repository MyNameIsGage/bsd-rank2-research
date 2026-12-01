"""Recompute and hash the prime-level Manin table; all working files stay in cache/."""
import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor
import ctypes as c
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
REF = HERE.parents[1] / "refined_mt/53295337"
sys.path.insert(0, str(REF))
import moments as m
from prime_traces import chunks, trace_file, LAST, STEP

CACHE = HERE / "cache"
DEFAULT_GP = Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"


def read_gp(gp, lo, hi):
    code = (f"E=ellinit([1,-1,0,94,9]);v=List();"
            f"forprime(p={lo},{hi},listput(v,ellap(E,p)));print(Vec(v));quit\n")
    start = monotonic()
    try:
        run = subprocess.run([gp, "-fq"], input=code, text=True, capture_output=True,
                             check=True, timeout=70)
    except subprocess.TimeoutExpired:
        if hi-lo < 1_000:
            raise
        middle = (hi+lo)//2
        left, a = read_gp(gp, lo, middle)
        right, b = read_gp(gp, middle+1, hi)
        return left+right, [{"lo":lo,"hi":hi,"stopped_at_seconds":70}]+a+b
    if run.stderr:
        raise RuntimeError(run.stderr)
    values = array("h", json.loads(run.stdout))
    assert values.itemsize == 2 and sys.byteorder == "little"
    return values, [{"lo":lo, "hi":hi, "prime_count":len(values),
                     "seconds":round(monotonic()-start, 3)}]


def recover_traces(start, gp):
    target = trace_file(CACHE, start)
    timing = target.with_suffix(".json")
    if target.exists() and timing.exists():
        return
    stop = min(start+STEP, LAST)
    values, rows = read_gp(gp, start+1, stop)
    tmp = target.with_suffix(".part")
    tmp.write_bytes(values.tobytes())
    tmp.replace(target)
    timing.write_text(json.dumps(rows)+"\n", encoding="utf-8")
    print(f"Primes ({start}, {stop}] checked", flush=True)


def run(gp, workers, ntt_workers):
    CACHE.mkdir(parents=True, exist_ok=True)
    for key in ("TEMP", "TMP", "TMPDIR"):
        os.environ[key] = str(CACHE)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lambda t: recover_traces(t, gp), reversed(list(chunks()))))
    reference = json.loads((REF/"moments.json").read_bytes())
    times = [row for t in chunks() for row in json.loads(trace_file(CACHE, t).with_suffix(".json").read_bytes())]
    (HERE/"trace_runs.json").write_text(json.dumps(times, indent=2)+"\n", encoding="utf-8")
    path, _, version = m.compile_native(CACHE, str(REF/"transform.c"))
    lib = c.CDLL(str(path))
    for name, args, result in [
        ("coefficients",[m.I,m.I,m.V,m.I,m.V,m.V],m.I), ("fold",[m.V,m.V],None),
        ("pack",[m.I,m.V,m.V,m.V],c.c_uint64), ("load_inputs",[m.V,m.V,m.U,m.V,m.V],None),
        ("roots",[m.U,m.U,m.I,m.V],m.I), ("stage",[m.V,m.U,m.U,m.V,m.I,m.U,m.U],None),
        ("product",[m.V,m.V,m.U],None), ("cycle",[m.V,m.U,m.V],None),
        ("edges",[m.V,m.V,m.U,m.U,m.U,m.D,m.V,m.V,m.V],m.D), ("bins",[m.U,m.U,m.U,m.V,m.V,m.V],None)
    ]:
        m.signature(lib,name,args,result)
    edge, inv, stats = m.calculate(CACHE, lib, ntt_workers)
    for k in ("prime_count","prime_trace_i16_sha256","prefix_sha256","integer_l1_norm","paired_edge_sha256"):
        assert stats[k] == reference[k], k
    for name, data in [("paired_edges.i8", edge), ("inverses.u32", inv)]:
        tmp = CACHE / (name+".part")
        with tmp.open("wb") as f:
            f.write(memoryview(data).cast("B"))
        tmp.replace(CACHE / name)
    print("Verified edge and inverse files ready", flush=True)
    replay = []
    for row in reference["rows"][:4]:
        q, r, g = (row[k] for k in ("q","r","g"))
        bb = (m.L*q)()
        lib.bins(q, r, pow(g,-1,r), inv, edge, bb)
        assert list(bb) == row["bins"]
        replay.append(dict(q=q,r=r,g=g,bins=list(bb)))
    receipt = dict(**stats, coefficient_source="PARI ellap at every prime through 4N",
                   compiler=version, array_layout="signed int8 indexed by t mod N; inverses are little-endian uint32",
                   inverse_sha256=hashlib.sha256(inv).hexdigest(), archived_cusp_controls=replay)
    (HERE/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default=shutil.which("gp.exe") or str(DEFAULT_GP))
    parser.add_argument("--workers",type=int,default=12)
    parser.add_argument("--ntt-workers",type=int,default=8)
    args = parser.parse_args()
    assert __debug__ and 1 <= args.workers <= 32 and 1 <= args.ntt_workers <= 32
    run(args.gp,args.workers,args.ntt_workers)
