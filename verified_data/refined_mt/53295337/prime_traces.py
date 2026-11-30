"""Cache consecutive prime traces from PARI in small reproducible intervals."""
import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess

N = 53295337
LAST = 4*N
STEP = 1000000


def chunks():
    return range(0, LAST, STEP)


def trace_file(directory, start):
    return directory / f"traces-{start:09d}.i16"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)

    def chunk(start):
        path = trace_file(args.cache, start)
        if path.exists():
            return
        stop = min(start+STEP, LAST)
        code = (f"E=ellinit([1,-1,0,94,9]);v=List();"
                f"forprime(p={start+1},{stop},listput(v,ellap(E,p)));print(Vec(v));quit\n")
        run = subprocess.run([args.gp, "-fq"], input=code, text=True,
                             capture_output=True, check=True)
        if run.stderr:
            raise RuntimeError(run.stderr)
        values = array("h", json.loads(run.stdout))
        assert values.itemsize == 2
        tmp = path.with_suffix(".part")
        tmp.write_bytes(values.tobytes())
        tmp.replace(path)
        print(stop, flush=True)

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(chunk, chunks()))


if __name__ == "__main__":
    main()
