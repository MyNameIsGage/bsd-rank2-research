"""Sum actual cusps independently of all localization and height data."""
import argparse
from array import array
import ctypes as c
from concurrent.futures import ThreadPoolExecutor
import hashlib
from itertools import combinations, product
import json
from math import prod
import mmap
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1]
sys.path.insert(0, str(ARCHIVE / "prime16231"))
from finite_layer import compile_native

CACHE = HERE.parent / "cochain/cache"
EXPECTED = json.loads((ARCHIVE / "refined_mt/53295337/moments.json").read_text())
LOCAL = json.loads((HERE / "weights.json").read_text())["rows"]
GENERATORS = {row[0]: row[2] for row in LOCAL}
U, I8, I64 = c.c_uint32, c.c_int8, c.c_int64


def table(p):
    logs = [-1] * p
    residue = 1
    for i in range(p - 1):
        assert logs[residue] < 0
        logs[residue] = (-i) % 3
        residue = residue * GENERATORS[p] % p
    assert residue == 1 and logs.count(-1) == 1
    return logs


def worker(dll, primes):
    n = prod(primes)
    degree = len(primes)
    lib = c.CDLL(str(dll))
    kernel = lib.moments
    kernel.argtypes = [U, U, U, c.c_int] + [c.c_void_p] * 6
    kernel.restype = None
    with (CACHE / "paired_edges.i8").open("rb") as a, (CACHE / "inverses.u32").open("rb") as b:
        with mmap.mmap(a.fileno(), 0, access=mmap.ACCESS_COPY) as edges, mmap.mmap(b.fileno(), 0, access=mmap.ACCESS_COPY) as inv:
            edge = (I8 * len(edges)).from_buffer(edges)
            inverses = (U * (len(inv) // 4)).from_buffer(inv)
            counts, bins = (I64 * 3**degree)(), (I64 * 3**degree)()
            logs = array("b", [v for p in primes for v in table(p)])
            kernel(n, 1, n//2 + 1, degree, (U * degree)(*primes), (I8 * len(logs)).from_buffer(logs),
                   edge, inverses, bins, counts)
            del edge, inverses
    cells = list(product(range(3), repeat=degree))
    assert len(set(counts)) == 1 and 2*sum(counts) == prod(p-1 for p in primes)
    assert sum(bins) == 0
    mixed = sum(prod(exponents)*value for exponents,value in zip(cells, bins))
    return dict(primes=primes, n=n, sign_pairs=sum(counts), pairs_per_bin=counts[0],
                bins=list(bins), mixed_integer=mixed, digit=mixed%3)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=["train", "holdout", "extension"])
    parser.add_argument("--worker", type=Path)
    parser.add_argument("primes", nargs="*", type=int)
    args=parser.parse_args()
    if args.worker:
        print(json.dumps(worker(args.worker, args.primes)))
        return
    if not args.stage:
        parser.error("select a stage")
    assert sys.byteorder == "little"
    assert (CACHE/"inverses.u32").stat().st_size == 4*53295337
    with (CACHE/"paired_edges.i8").open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == EXPECTED["paired_edge_sha256"]
    dll, _, version = compile_native(CACHE, str(HERE / "moments.c"))
    primes = list(GENERATORS)
    first = primes[:7]
    core = [s for k in range(1,5) for s in combinations(first,k)]
    if args.stage == "extension":
        quartets = [s for s in combinations(primes,4) if prod(s) <= 20_000_000]
        divisors = {t for s in quartets for k in range(1,5) for t in combinations(s,k)}
        slate = sorted(divisors.difference(core), key=lambda s: (len(s), s))
    else:
        slate = [s for s in core if (first[-1] in s) == (args.stage == "holdout")]
    def run(s):
        result = subprocess.run([sys.executable, "-B", str(Path(__file__)), "--worker", str(dll), *map(str,s)],
                                text=True, capture_output=True, timeout=80)
        if result.returncode:
            raise RuntimeError(result.stderr)
        return json.loads(result.stdout)
    with ThreadPoolExecutor(max_workers=5) as pool:
        rows=list(pool.map(run, slate))
    output=dict(stage=args.stage, worker_deadline_seconds=80, compiler=version,
                paired_edge_sha256=EXPECTED["paired_edge_sha256"], rows=rows)
    (HERE/(args.stage+".json")).write_text(json.dumps(output, indent=2)+"\n", encoding="utf8")
    print(len(rows),"conductors,",sum(r["sign_pairs"] for r in rows),"paired cusps")


if __name__=="__main__":
    main()
