"""Sparse plus symbols by unitary Atkin-Lehner transport and fixed-point sums."""
from collections import defaultdict
from ctypes import CDLL, POINTER, c_int, c_longlong, c_ulonglong
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
import os
import subprocess
import numpy as np

HERE = Path(__file__).resolve().parent
N = 234446
PRIMES = (5, 7, 11, 13)
AP = {5: -4, 7: -5, 11: -6, 13: -6}
MAX_TERMS = 3 * 485 * 7**4
SCALE = 1 << 130
OMEGA = 1486335923631667768
UNIT = 10**18


def check(cond, why):
    if not cond:
        raise ValueError(why)


def compile_kernel(cc, folder):
    dll = Path(folder) / ("kernel.dll" if os.name == "nt" else "kernel.so")
    flags = ["-shared", "-O3", "-Wall", "-Wextra", "-Werror"]
    if os.name == "nt":
        flags += ["--target=x86_64-w64-windows-gnu", "-ffreestanding", "-nostdlib",
                  "-fuse-ld=lld", "-Wl,--entry,rankfour_entry"]
    else:
        flags += ["-fPIC"]
    subprocess.run([cc, *flags, str(HERE / "kernel.c"), "-o", str(dll)], timeout=30, check=True)
    lib = CDLL(str(dll))
    ptr = POINTER(c_int)
    lib.fold.argtypes = [ptr, c_int, c_int, c_ulonglong, POINTER(c_longlong)]
    lib.weighted.argtypes = [c_int, ptr, c_int, c_int, ptr] + [c_int]*4
    lib.parent.argtypes = [c_int]*8 + [ptr]
    return lib


def pi_floor():
    # Machin's identity. Each arctan is bracketed by consecutive partial sums.
    def bounds(a):
        s = sum(Fraction((-1)**k, (2*k+1)*a**(2*k+1)) for k in range(40))
        return s, s + Fraction(1, 81*a**81)
    l5, u5 = bounds(5)
    l239, u239 = bounds(239)
    lo, hi = (16*l5-4*u239)*SCALE, (16*u5-4*l239)*SCALE
    check(lo//1 == hi//1, "pi bound")
    return lo//1


PI = pi_floor()


def period_check():
    # The three real roots of 4x^3+b2*x^2+2*b4*x+b6, at scale 2^130.
    D = SCALE

    def cubic(x):
        return ((4*x-3*D)*x-316*D**2)*x+1156*D**3

    def root(l, u):
        sign = cubic(l) > 0
        check(sign != (cubic(u) > 0), "root bracket")
        while u-l > 1:
            m = (l+u)//2
            if (cubic(m) > 0) == sign:
                l = m
            else:
                u = m
        return l, u

    a, b, c = root(11*D//2, 6*D), root(5*D, 11*D//2), root(-16*D, 0)
    lo, hi = isqrt((a[0]-b[1])*D), isqrt((a[1]-c[0])*D)+1
    # Enclose both AGM entries separately with directed integer rounding.
    a0, a1 = isqrt((a[0]-c[1])*D), hi
    b0, b1 = lo, isqrt((a[1]-b[0])*D)+1
    for _ in range(12):
        a0, b0 = (a0+b0)//2, isqrt(a0*b0)
        a1, b1 = (a1+b1+1)//2, isqrt(a1*b1)+1
    check((OMEGA-1)*a1 < PI*UNIT and (PI+1)*UNIT < (OMEGA+1)*b0, "real period")


def exp_scale(m, Q):
    # x=2*pi/(m*sqrt(Q)) < 0.02. Degree 12, then truncate to 62 bits.
    x = 2*PI*SCALE//(m*isqrt(Q*SCALE**2))
    term = value = SCALE
    for k in range(1, 13):
        term = (-term*x)//(k*SCALE)
        value += term
    return value >> 68


def cosine(j, m):
    # 0 <= x <= pi. Degree 48, then truncate to 42 bits.
    x = 2*PI*min(j, m-j)//m
    xx = x*x//SCALE
    term = value = SCALE
    for k in range(2, 49, 2):
        term = (-term*xx)//(k*(k-1)*SCALE)
        value += term
    return value >> 88


def coefficients(gp):
    expression = f"E=ellinit([1,-1,0,-79,289]);print(ellan(E,{MAX_TERMS}));quit\n"
    proc = subprocess.run([gp, "-q", "-f", "-s", "384M"], input=expression.encode("ascii"),
                          capture_output=True, check=True, timeout=80)
    check(not proc.stderr, proc.stderr[:500])
    data = proc.stdout.strip()
    check(data[:1] == b"[" and data[-1:] == b"]", "GP output")
    an = np.fromstring(data[1:-1], dtype=np.int32, sep=",")
    check(len(an) == MAX_TERMS and an[0] == 1, "coefficient count")
    for p, ap in {2: -1, 117223: 1, **AP}.items():
        check(an[p-1] == ap, (p, an[p-1]))
    return an


def walk(a, m):
    """Farey edges gD0 from infinity to a/m, using a signed first column."""
    x0, y0, x1, y1 = 0, 1, 1, 0
    while m:
        q, rem = divmod(a, m)
        x, y = q*x1+x0, q*y1+y0
        sign = x1*y-y1*x
        check(abs(sign) == 1, "Farey determinant")
        yield sign*x1, x, sign*y1, y
        x0, y0, x1, y1, a, m = x1, y1, x, y, m, rem


def key(x, y):
    if not y:
        return (0, 0)
    if y < 0:
        x, y = -x, -y
    g = gcd(x, y)
    x, y = x//g, y//g
    x %= y
    return min(x, y-x), y


def requests():
    # Include every translated endpoint, all direct packets, and Wuthrich's checks.
    needed = {key(1, 27), key(1, 7), key(0, 1), key(1, 21), key(10, 27),
              key(19, 27), key(1, 3), key(1, 9)}
    for p in PRIMES:
        if p in (5, 7):
            needed.update(key(a, p**4) for a in range(1, p**4) if a%p)
        for m in (p, p*p, p**3):
            needed.update(key(a, m) for a in range(1, m) if a%p)
        for b in range(1, p*p):
            if b%p:
                for a, x, c, y in walk(b, p*p):
                    for n, d in [(a, c), (x, y)]:
                        needed.update([key(n, d), key(p*n, d)])
                        needed.update(key(n+t*d, p*d) for t in range(p))
    grouped = defaultdict(set)
    for a, m in needed:
        if m:
            grouped[m].add(a)
    return grouped


def extract(gp, lib):
    period_check()
    an = coefficients(gp)
    ptr = an.ctypes.data_as(POINTER(c_int))
    out, stats = {(0, 0): 0}, []
    for m, targets in sorted(requests().items()):
        Q = N//gcd(m, N)
        check(Q in (117223, N) and gcd(m, Q) == 1, "Atkin-Lehner width")
        terms = 3*m*(isqrt(Q)+1)
        buckets = (c_longlong*m)()
        check(terms <= len(an) and lib.fold(ptr, terms, m, exp_scale(m, Q), buckets), "fold")
        coeffs = list(buckets)
        cos = [cosine(j, m) for j in range(m)]
        memo = {}

        def real(a):
            a = min(a, m-a)
            if a not in memo:
                memo[a] = sum(v*cos[(a*i)%m] for i, v in enumerate(coeffs))
            return memo[a]

        maximum = 0
        for a in sorted(targets):
            u = pow(Q*a, -1, m) if m > 1 else 0
            # Both Atkin-Lehner signs are -1. Real parts ignore the sign of u.
            v = (real(a)+real(u))*UNIT
            den = OMEGA << 82
            s = (v+den//2)//den
            residual = abs(v-s*den)
            check(residual*100 < den and abs(s) <= 100, (a, m, s, residual/den))
            maximum = max(maximum, (residual*10**12+den-1)//den)
            out[a, m] = s
        stats.append((m, Q, terms, len(targets), maximum))
    check(out[0, 1] == out[1, 7] == 0 and out[1, 21] == 1, "normalization checks")
    check(sum(out[key(1+9*t, 27)] for t in range(3)) + out[1, 3] == -3*out[1, 9], "T3")
    for d in (5, 13):
        twist = sum((1 if pow(a, (d-1)//2, d) == 1 else -1)*out[key(a, d)] for a in range(1, d))
        check(twist == 32, ("Birch twist", d, twist))
    return out, stats, sha256(an.astype("<i4").tobytes()).hexdigest()
