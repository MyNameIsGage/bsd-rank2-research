"""Compare every stored entry with PARI's direct classical path and cyclic polynomial computations."""

import argparse
import hashlib
import json
from pathlib import Path
import platform
import struct
import subprocess
import time


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p", type=int)
    parser.add_argument("--gp", type=Path, required=True)
    args = parser.parse_args()
    p = args.p
    source = here / "cache_verify.gp"
    cache = here / f"rows_{p}.bin"
    raw = cache.read_bytes()
    if struct.unpack_from("<8sIII", raw) != (b"BSDROWS1", p, 389, 390):
        raise ValueError("row cache header mismatch")
    rowfmt = struct.Struct(f"<{3+2*p}H")
    if len(raw) != 20 + 390 * rowfmt.size:
        raise ValueError("row cache size mismatch")
    started = time.monotonic()
    args_gp = [str(args.gp), "-fq"]
    print(f"Python {platform.python_version()} p={p} command: {args_gp}", flush=True)
    print(f"cache SHA256 {hashlib.sha256(raw).hexdigest()}", flush=True)
    print(f"GP program SHA256 {hashlib.sha256(source.read_bytes()).hexdigest()}", flush=True)
    verified = 0
    with subprocess.Popen(args_gp, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          text=True, encoding="ascii", errors="strict") as proc:
        try:
            proc.stdin.write(f"p={p};\n" + source.read_text(encoding="utf8") + "\n")
            proc.stdin.close()
            for line in proc.stdout:
                y, binf, b, h = json.loads(line)
                if y != verified or len(b) != p or len(h) != p:
                    raise ValueError(f"malformed output at row {verified}")
                stored = rowfmt.unpack_from(raw, 20 + y*rowfmt.size)
                u = sum(b) % p
                w = sum(i*v for i,v in enumerate(b)) % p
                if (u,w,binf%p) != stored[:3]:
                    raise ValueError(f"finite moments or infinite row entry mismatch at y={y}")
                if tuple(v % p for v in b) != stored[3:p+3]:
                    raise ValueError(f"direct Hecke path mismatch at y={y}")
                if tuple(h) != stored[3+p:]:
                    raise ValueError(f"exact field polynomial convolution mismatch at y={y}")
                verified += 1
                if verified in {5, 100, 200, 300}:
                    print(f"verified {verified}/390 rows after {time.monotonic()-started:.3f}s", flush=True)
            if proc.wait() != 0 or verified != 390:
                raise RuntimeError(f"GP exited {proc.returncode}; verified only {verified} rows")
        finally:
            if proc.poll() is None:
                proc.kill()
    print(f"PASS: {390*p} direct finite classical Hecke paths, all 390 infinite paths, "
          f"{390*2} finite moments, {390*p} independent field Cauchy sums. "
          f"elapsed_s={time.monotonic()-started:.3f}", flush=True)


if __name__ == "__main__":
    main()
