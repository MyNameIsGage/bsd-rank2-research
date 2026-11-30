"""Rebuild every 389a1 plus Manin edge by certified Fourier integration and
sum the normalized symbols over every unit for the 317c1b9 samples.

python -B verified_data/mt_converse_audit/analytic_replay.py --gp PATH_TO_GP --output PATH
Requires Python 3.10+, a C compiler and PARI/GP. GP checks the curve invariants
and Fourier coefficients. Neither GP modular symbols nor stored symbol values
are inputs to the reconstruction or the moment sum.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, comb, factorial, floor, isqrt
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
from time import monotonic

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE.parent / "ota_audit"))
sys.path.insert(0, str(HERE.parent / "prime16231"))
from benchmark_moments import (PI_LOW, PI_HIGH, SCALE, cos_error_units,
                               cos_scaled, exp_neg_partial, sqrt_interval, verify_pi)
from finite_layer import compile_native

N = 389
MODEL = [0, 1, 1, -2, 0]
PIN = "317c1b9"


def component_period():
    # The three distinct real roots e3 < e2 < e1 of (2y+1)^2 give
    # the real period pi/AGM(sqrt(e1-e3),sqrt(e1-e2)) of dx/(2y+1).
    def cubic(x):
        return ((4*x + 4)*x - 8)*x + 1

    def root(a, b):
        a, b = Q(a), Q(b)
        assert cubic(a)*cubic(b) < 0
        for _ in range(100):
            mid = (a+b)/2
            if cubic(a)*cubic(mid) > 0:
                a = mid
            else:
                b = mid
        return a, b

    e3 = root(-3, -1)
    e2 = root(0, Q(1, 4))
    e1 = root(Q(1, 2), 1)
    al = sqrt_interval(e1[0]-e3[1])[0]
    au = sqrt_interval(e1[1]-e3[0])[1]
    bl = sqrt_interval(e1[0]-e2[1])[0]
    bu = sqrt_interval(e1[1]-e2[0])[1]
    for _ in range(8):
        al, bl = (al+bl)/2, sqrt_interval(al*bl)[0]
        au, bu = (au+bu)/2, sqrt_interval(au*bu)[1]
    lo, hi = PI_LOW/au, PI_HIGH/bl
    assert Q("2.49021256085505507532135") < lo < hi < Q("2.49021256085505507532136")
    return lo, hi


def coefficients(lib, last):
    assert last < 65536
    smallest = list(range(last+1))
    for p in range(2, isqrt(last)+1):
        if smallest[p] == p:
            for k in range(p*p, last+1, p):
                if smallest[k] == k:
                    smallest[k] = p
    squares = (ctypes.c_ubyte * (last+1))()
    prime_trace = {2: -2}  # The model has four affine points over F_2.
    a = [0, 1]
    for n in range(2, last+1):
        p = smallest[n]
        if n == p and p != 2:
            prime_trace[p] = lib.trace_odd(p, squares)
        m = n//p
        apower = 0 if p == N or m % p else p*a[m//p]
        a.append(prime_trace[p]*a[m] - apower)
    assert prime_trace[N] == 1
    return a


def gp_crosscheck(gp, a):
    program = (
        "E=ellinit([0,1,1,-2,0]);\n"
        "print([version(),E.disc,ellglobalred(E)[1],ellrootno(E),"
        "elltors(E)[1],#ellisomat(E,0,1)[1]]);\n"
        f"print(ellan(E,{len(a)-1}));\n"
    )
    run = subprocess.run([gp, "-fq"], input=program, capture_output=True,
                         text=True, check=True)
    invariants, pari_coeffs = map(json.loads, run.stdout.splitlines())
    assert invariants[1:] == [389, 389, 1, 1, 1] and a[1:] == pari_coeffs
    return invariants[0]


def rebuild_edges(a, period):
    # M(a/t) = Re(2*pi*i*integral(infty,a/t) f dz)/Omega+.
    # Fricke continuation at height 1/(t*sqrt(N)) for a=-1 has
    # second numerator b=1/N mod t and sign +1 (the functional-equation sign).
    # Prime level gives rational cusps, E(Q)_tors=0 and the semistable
    # optimal curve has Manin constant ±1 (singleton rational isogeny class).
    # The positive discriminant makes Re(period lattice) = Omega+ Z.
    sqrt_lo, sqrt_hi = sqrt_interval(Q(N))
    assert sum(Q(20**j, factorial(j)) for j in range(70)) > 480000000
    cos_err = cos_error_units()
    worst_width = Q(0)
    integrals = [0]
    for t in range(1, N):
        k = 64*t
        c_lo, c_hi = 2*PI_LOW/(t*sqrt_hi), 2*PI_HIGH/(t*sqrt_lo)
        assert c_lo*k >= 20
        zl, zu = exp_neg_partial(c_hi, 25), exp_neg_partial(c_lo, 26)
        z = int(SCALE*zl)
        assert 0 < zl <= zu < 1 and SCALE*zu <= z+2
        cosines = [cos_scaled(j, t) for j in range(t)]
        powers = SCALE
        sums = [0]*t
        for n in range(1, k+1):
            powers = (powers*z)//SCALE
            sums[n % t] += (powers*a[n])//n
        b = pow(N, -1, t) if t > 1 else 0
        center = Q(sum(s*(cosines[j]+cosines[(j*b) % t])
                       for j, s in enumerate(sums)), SCALE**2)
        # Deligne plus d(n)<=2 sqrt(n) gives |a_n|/n<=2, including bad
        # powers. z^k <= exp(-20), and computing z^n costs <3n scale units.
        tail = 2/(480000000*(1-zu))
        power_error = Q(3*k*(k+1)+k, SCALE)
        cosine_error = cos_err*sum(abs(s) for s in sums)/SCALE**2
        err = 2*(tail+power_error+cosine_error)
        lo = min((center-err)/omega for omega in period)
        hi = max((center+err)/omega for omega in period)
        if ceil(lo) != floor(hi):
            raise ArithmeticError(f"Fourier integral for -1/{t} has no unique integer")
        integrals.append(ceil(lo))
        worst_width = max(worst_width, hi-lo)
    m0 = integrals[1]  # -1/1 is equivalent to 0 by translation.
    edges = [-m0] + [v-m0 for v in integrals[1:]] + [m0]
    # The initial infinity-to-zero edge contributes zero to every cusp path.
    assert len(edges) == 390 and edges[N] == 0
    assert all(edges[t] == edges[-t % N] for t in range(N))
    return edges, ceil(10**9*worst_width)


def prime_divisors(n):
    factors = []
    d = 2
    while d*d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        factors.append(n)
    return factors


def exact_row(q, r, g, kind, lib, table, threads):
    assert prime_divisors(q) == [q] and prime_divisors(r) == [r] and (r-1) % q == 0
    assert pow(g,r-1,r) == 1 and all(pow(g,(r-1)//d,r) != 1 for d in prime_divisors(r-1))
    assert r < 2**31 and 2*r*2*r.bit_length()*max(map(abs, table)) < 2**63
    inv_g = pow(g, -1, r)
    bins = [0]*q
    counts = [0]*q
    cuts = [(r-1)*i//threads for i in range(threads+1)]
    kernel = lib.sum_all
    def piece(left, right):
        partial = (ctypes.c_int64*q)()
        visited = (ctypes.c_uint32*q)()
        next_unit = kernel(q,r,inv_g,pow(inv_g,left,r),left,right,table,partial,visited)
        assert next_unit == pow(inv_g,right,r) and sum(visited) == right-left
        return list(partial), list(visited)
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for partial, visited in pool.map(piece,cuts[:-1],cuts[1:]):
            bins = [x+y for x,y in zip(bins,partial)]
            counts = [x+y for x,y in zip(counts,visited)]
    assert counts == [(r-1)//q]*q
    weights = [(-j) % q for j in range(q)]
    moments = [sum(b*comb(x,k) for x,b in zip(weights,bins)) % q for k in range(3)]
    return {"kind":kind,"q":q,"r":r,"g":g,"all_unit_count":sum(counts),
            "units_per_bin":counts[0],
            "bins":bins,"moments":moments,"h":moments[2]}


def read_pinned(name):
    data = subprocess.check_output(["git","show",f"{PIN}:verified_data/mt_converse/{name}"],
                                   cwd=ROOT, text=True)
    return [json.loads(line) for line in data.splitlines()]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gp",default="gp")
    ap.add_argument("--workers",type=int,default=8)
    ap.add_argument("--output",type=Path)
    args = ap.parse_args()
    assert 1 <= args.workers <= 64
    start = monotonic()
    verify_pi()
    period = component_period()
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as build:
        path, _, compiler = compile_native(build,str(HERE/"analytic_all_units.c"))
        lib = ctypes.CDLL(str(path))
        u32 = ctypes.c_uint32
        i8 = ctypes.c_int8
        lib.trace_odd.argtypes = [u32,ctypes.POINTER(ctypes.c_ubyte)]
        lib.trace_odd.restype = ctypes.c_int
        lib.sum_all.argtypes = [u32]*6 + [ctypes.POINTER(i8),ctypes.POINTER(ctypes.c_int64),
                                          ctypes.POINTER(u32)]
        lib.sum_all.restype = u32
        a = coefficients(lib, 64*(N-1))
        gp_version = gp_crosscheck(args.gp, a)
        edges, width = rebuild_edges(a,period)
        table_hash = sha256(bytes(x+128 for x in edges)).hexdigest()
        archived = json.loads((HERE.parent/"prime16231"/"manin_table.json").read_text())
        assert edges == archived["numerators"], "independent period/edge check"
        print(f"390 certified edges, max interval width <= {width}e-9, sha256 {table_hash}",
              flush=True)
        inv = [0]+[pow(t,-1,N) for t in range(1,N)]
        table = (i8*(N*N))(*[edges[u*inv[l] % N] if l else edges[N]
                              for l in range(N) for u in range(N)])
        original = read_pinned("regulator_receipt.jsonl") + read_pinned("character_witness.jsonl")
        schedule = [(x["q"],x["r"],x["g"],"local_control" if x.get("control") else "pinned")
                    for x in original]
        schedule += [(7,29827183,6,"least_root_control"),(7,27992819,2,"least_root_control"),
                     (7,1692167,7,"historical_zero"),(5,13001,3,"historical_zero"),
                     (5,6104201,3,"prescribed_matrix_control")]
        rows = []
        for q,r,g,kind in schedule:
            result = exact_row(q,r,g,kind,lib,table,args.workers)
            print(json.dumps(result),flush=True)
            rows.append(result)
    assert sum(x["kind"] == "pinned" for x in rows) == 14
    assert rows[0]["moments"] == [0,0,3] and rows[1]["bins"] == [0,0,0]
    for fresh,old in zip(rows,original):
        if "bins" in old:
            assert fresh["bins"] == old["bins"] and fresh["h"] == old["h"]
            assert fresh["moments"][:2] == [0,0]
            assert fresh["h"] == -2*old["corrected_discriminant"] % old["q"]
    extra_controls = rows[len(original):]
    assert [r["h"] for r in extra_controls[:4]] == [0,3,0,0]
    least_expected = [[114,1726,-940,-940,1726,114,-1800],[812,812,-2586,4026,-4504,4026,-2586]]
    assert [r["bins"] for r in extra_controls[:2]] == least_expected
    receipt = {"audit_commit":PIN,"model":MODEL,"level":N,"normalization":
               "Re(2*pi*i int_infinity^a/r f dz)/positive real component period",
               "component_period_bracket":["2.49021256085505507532135","2.49021256085505507532136"],
               "fourier_last":len(a)-1,"fourier_all_coefficients_crosschecked":True,
               "edge_count":len(edges),"edge_sha256_offset_128":table_hash,
               "max_normalized_integral_interval_width_billionths":width,
               "compared_archived_edges_after_reconstruction":True,
               "orientation":"Y = sigma^(-1)-1; bin j contains exponent log_g(a)=j mod q",
               "python":platform.python_version(),"gp":gp_version,"compiler":compiler,
               "workers":args.workers,"wall_seconds":round(monotonic()-start,2),"rows":rows}
    if args.output:
        args.output.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print(f"Verified {len(rows)} exhaustive sums in {receipt['wall_seconds']} seconds.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to keep all arithmetic assertions.")
    main()
