"""Enumerate the million-prime cutoff with the archived Cartier and sigma algorithms."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import ctypes
import hashlib
import json
from math import isqrt
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1] / "uniformity_wall"
sys.path.insert(0, str(ARCHIVE))
from sigma import compile_native, heights
from sigma_controls import anomalous_gram

LIMIT = 1_000_000
FIELDS = ["q", "a_q", "reduction", "cartier_omega", "cartier_xomega", "E2_mod_q",
          "height_P", "height_Q", "height_PplusQ", "R_scaled", "scale_exponent",
          "modulus_exponent", "valuation"]


def primes():
    sieve = bytearray([1]) * (LIMIT + 1)
    for i in range(2, isqrt(LIMIT)+1):
        if sieve[i]:
            sieve[i*i::i] = bytes((LIMIT-i*i)//i + 1)
    return [p for p in range(5, LIMIT+1) if sieve[p]]


def cartier_data(qs, workers):
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        dll, _, compiler = compile_native(tmp, str(ARCHIVE / "cartier.c"))
        lib = ctypes.CDLL(str(dll))
        lib.cartier.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_int)]
        lib.cartier.restype = None
        def one(p):
            out = (ctypes.c_int*2)()
            lib.cartier(p, out)
            return tuple(out)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            values = list(pool.map(one, qs))
    return values, compiler


def trace(p, a):
    if p <= 13:
        # Hasse's interval can contain two representatives. Directly count the fibres.
        return -sum((v if v <= 1 else -1) for x in range(p)
                    for v in [pow((4*x**3+4*x*x-8*x+1) % p, (p-1)//2, p)])
    ap = a-p if 2*a > p else a
    if ap*ap > 4*p:
        raise ArithmeticError(f"Hasse bound at {p}")
    return ap


def compute(p, a, b):
    ap = trace(p, a)
    if a != ap % p:
        raise ArithmeticError(f"Cartier trace mismatch at {p}")
    row = dict(q=p, a_q=ap, cartier_omega=a, cartier_xomega=b)
    if p == 389 or a == 0:
        return dict(row, reduction="bad" if p == 389 else "supersingular"), None
    e2 = (4+12*b*pow(a,-1,p)) % p
    row["E2_mod_q"] = e2
    n = p+1-ap
    if n % p:
        hs, R = heights(p,n,e2)
        if R == 0:
            v = ">=2"  # Raise the precision independently before concluding the exact valuation.
        else:
            v = int(R % p == 0)
        return dict(row, reduction="ordinary", height_P=hs[0],height_Q=hs[1],
                    height_PplusQ=hs[2],R_scaled=R,scale_exponent=0,modulus_exponent=2,
                    valuation=v), None
    if n != p:
        raise ArithmeticError(f"unexpected anomalous group order at {p}")
    # Only the slope mod p is known. The determinant is affine in its next digit
    # mod p^3 (the height perturbation is in p^2). Two values certify constancy.
    hs, det0 = anomalous_gram(p,e2)
    hs1, det1 = anomalous_gram(p,e2+p)
    if det0 != det1 or any((x-y) % (p*p) for x,y in zip(hs,hs1)):
        raise ArithmeticError(f"lift Frobenius slope at {p}")
    if det0 == 0:
        raise ArithmeticError(f"anomalous determinant needs another digit at {p}")
    v_scaled = 0 if det0%p else (1 if det0%(p*p) else 2)
    detail = dict(q=p,E2_mod_q=e2,scaled_gram_at_lift_0=hs,scaled_gram_at_lift_1=hs1,
                  scaled_det_at_lift_0=det0,scaled_det_at_lift_1=det1)
    return dict(row, reduction="anomalous",R_scaled=det0,scale_exponent=4,
                modulus_exponent=3,valuation=v_scaled-4), detail


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n",b"\n")).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--outdir",type=Path,default=HERE)
    args = parser.parse_args()
    args.outdir.mkdir(exist_ok=True,parents=True)
    qs = primes()
    coefficients, compiler = cartier_data(qs,args.workers)
    rows, anomalous = [], []
    for p, (a,b) in zip(qs,coefficients,strict=True):
        row, detail = compute(p,a,b)
        rows.append(row)
        if detail is not None:
            anomalous.append(detail)
    out = args.outdir / "regulators.csv"
    with out.open("w",encoding="ascii",newline="") as f:
        writer = csv.DictWriter(f,FIELDS,lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (args.outdir / "anomalous.json").open("w",encoding="ascii",newline="\n") as f:
        f.write(json.dumps(anomalous,indent=2)+"\n")
    report = dict(curve="389a1",model=[0,1,1,-2,0],basis=[[0,0],[1,0]],
                  gamma="1+q",primes=len(qs),interval=[5,LIMIT],compiler=compiler,
                  python=sys.version.split()[0],cartier_sha256_lf=digest(ARCHIVE/"cartier.c"),
                  sigma_sha256_lf=digest(ARCHIVE/"sigma.py"),csv_sha256_lf=digest(out),
                  reductions=dict(Counter(z["reduction"] for z in rows)),
                  ordinary_valuations=dict(Counter(str(z["valuation"]) for z in rows if "valuation" in z)),
                  E2_zeros=[z["q"] for z in rows if z.get("E2_mod_q")==0],
                  positive=[z for z in rows if z.get("valuation") in (1,">=2")])
    with (args.outdir / "summary.json").open("w",encoding="ascii",newline="\n") as f:
        f.write(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report))


if __name__ == "__main__":
    main()
