"""Enclose every full-period paired modular symbol at the first eligible triple."""
from fractions import Fraction
from decimal import Decimal, getcontext
import hashlib
from itertools import combinations
import json
from math import ceil, gcd, isqrt, prod
from pathlib import Path
import sys

import numpy as np
from numba import njit

from traces import CACHE, HERE, STEP, LIMIT

sys.path.insert(0,str(HERE.parents[1] / "nontrivial_sha/intervals"))
from certify import exact, period, pi_ball, S

N = 196794
Q = 1 << 40
Z = Decimal
getcontext().prec = 65
PI = Z("3.1415926535897932384626433832795028841971693993751058209749445923")
CURVE = dict(a=[1,-1,0,-672055191,-6705708066275], delta=253733468226421248,
             roots=[tuple(map(Fraction, bracket)) for bracket in
                    [(-14968,-14967),(-14967,-14966),(29934,29935)]])
ROOTS = {11:2,31:3,131:2}
ANFILE = CACHE / "an.i32"


@njit
def coefficients(an, start, stop, traces):
    factors = np.zeros(stop-start,dtype=np.int32)
    p = 2
    while p*p<=stop:
        for k in range(max(p*p, ((start+p)//p)*p),stop+1,p):
            if factors[k-start-1] == 0:
                factors[k-start-1] = p
        p += 1
    position = 0
    for k in range(start+1,stop+1):
        if k == 1:
            an[k] = 1
            continue
        p = factors[k-start-1]
        if p == 0:
            value = traces[position]
            position += 1
        else:
            m = k//p
            value = np.int64(an[p])*an[m]
            if m%p == 0 and N%p != 0:
                value -= np.int64(p)*an[m//p]
        assert abs(value) < 2**31
        an[k] = value
    assert position == len(traces)


def prepare():
    runs = json.loads((HERE/"trace-runs.json").read_bytes())
    an = np.memmap(ANFILE,dtype="<i4",mode="w+",shape=(LIMIT+1,))
    assert len(runs) == (LIMIT+STEP-1)//STEP
    for expected_start,row in zip(range(0,LIMIT,STEP),runs):
        start,stop = row["start_exclusive"],row["stop"]
        assert start == expected_start and stop == min(start+STEP,LIMIT)
        raw = (CACHE/f"ap-{start}.bin").read_bytes()
        assert hashlib.sha256(raw).hexdigest() == row["sha256"]
        coefficients(an,start,stop,np.frombuffer(raw,dtype="<i2"))
    return an


@njit
def fold(an, n, last, short, blocks):
    bins = np.zeros(n)
    absolute = 0.0
    for k in range(1,last+1):
        t = an[k] * blocks[k//len(short)] * short[k%len(short)] / k
        bins[k%n] += t
        absolute += abs(t)
    return bins,absolute


def trig(p):
    """Complex p-th roots scaled by Q, computed with a degree-122 Taylor series."""
    cosines, sines = [], []
    for i in range(p):
        x = 2*PI*(i if 2*i<p else i-p)/p
        c,s = Z(1),x
        cc,ss = c,s
        for k in range(1,62):
            c *= -x*x/((2*k)*(2*k-1))
            s *= -x*x/((2*k)*(2*k+1))
            cc += c
            ss += s
        cosines.append(int((Q*cc).to_integral_value()))
        sines.append(int((Q*ss).to_integral_value()))
    return cosines,sines


def transform(bins, primes):
    """Exact CRT-factorized DFT of fixed-point inputs; keep all intermediate bits."""
    n = prod(primes)
    real = np.empty(primes,dtype=object)
    for k,v in enumerate(bins):
        real[tuple(k%p for p in primes)] = int(round(v*Q))
    imag = np.zeros(primes,dtype=object)
    for axis,p in enumerate(primes):
        c,s = trig(p)
        g = pow(n//p,-1,p)
        i = np.array([[(g*j*k)%p for j in range(p)] for k in range(p)])
        C,Sn = np.array(c,dtype=object)[i],np.array(s,dtype=object)[i]
        re,im = np.moveaxis(real,axis,-1),np.moveaxis(imag,axis,-1)
        r = re@C - im@Sn
        j = re@Sn + im@C
        real,imag = np.moveaxis(r,-1,axis),np.moveaxis(j,-1,axis)
    return real, Q**(1+len(primes))


def real_grid(an, primes):
    n = prod(primes)
    h = 2*PI/(Z(n)*Z(N).sqrt())
    last = min(LIMIT,ceil(39/h))
    # For small n the analytic truncation is shorter. The 120 million truncation
    # at the largest n still makes h*last greater than 38.
    assert h*last>38
    block = 8192
    short = np.array([float((-h*i).exp()) for i in range(block)])
    bases = np.array([float((-h*block*i).exp()) for i in range(last//block+1)])
    bins, absolute = fold(an,n,last,short,bases)
    assert absolute < 10000
    real,den = transform(bins,primes)
    # Uniform absolute error for one R(a). See the proof in README.md.
    error = Fraction(1,2000000)
    return real, den, error, last, absolute


def recognize(value, error, omega):
    # By integral modular parametrization the normalized value is in (1/81) Z.
    M = 81
    ends = [M*(value+sgn*2*error)/per for sgn in [-1,1] for per in omega]
    lo,hi = min(ends),max(ends)
    numerator = ceil(lo)
    assert numerator == hi.numerator//hi.denominator, (float(lo),float(hi))
    assert numerator%M==0, numerator
    return numerator//M, (hi-lo)/M


def mixed(an, primes, omega):
    n = prod(primes)
    real, den, error, last, absolute = real_grid(an,primes)
    logs = {}
    for p in primes:
        logs[p] = {pow(ROOTS[p],j,p):j%5 for j in range(p-1)}
        assert len(logs[p]) == p-1
    shape = (5,)*len(primes)
    counts,sums = np.zeros(shape,dtype=int),np.zeros(shape,dtype=int)
    max_width = Fraction(0)
    first = []
    for a in range(1,(n+1)//2):
        if gcd(a,n)!=1:
            continue
        b = -pow(N*a,-1,n) % n
        value = Fraction(real[tuple(a%p for p in primes)] -
                         real[tuple(b%p for p in primes)],den)
        integer,width = recognize(value,error,omega)
        index = tuple(logs[p][a%p] for p in primes)
        counts[index] += 1
        sums[index] += integer
        max_width = max(max_width,width)
        if len(first)<6:
            first.append([a,b,integer])
    pairs = prod(p-1 for p in primes)//2
    assert np.all(counts == pairs//5**len(primes))
    D = sum(prod(index)*int(sums[index]) for index in np.ndindex(shape))
    return dict(primes=list(primes), primitive_roots=[ROOTS[p] for p in primes],
                conductor=n, terms=last, absolute_weight_l1_upper=ceil(absolute*1.000001),
                paired_symbols=pairs, grid=sums.tolist(), signed_full_integer=D,
                full_digit_mod5=D%5, component_digit_mod5=(2*D)%5,first_cusp_controls=first,
                max_normalized_width_upper_millionths=ceil(max_width*10**6))


def main():
    an = prepare()
    om = period(CURVE,pi_ball()).scale(1,2)
    bounds = Fraction(om.lo,S),Fraction(om.hi,S)
    # A small independent prefix from a direct ellan check is recorded in controls.json.
    prefix_hash = hashlib.sha256(an[1:1001].tobytes()).hexdigest()
    rows = []
    for length in range(1,4):
        for primes in combinations(ROOTS,length):
            row = mixed(an,primes,bounds)
            rows.append(row)
            print(primes,row["signed_full_integer"],row["full_digit_mod5"],flush=True)
            receipt = dict(model=CURVE["a"], coefficient_prime=5, rank=1,
                           positive_connected_period=om.decimal_bounds(35),
                           coefficient_prefix_sha256=prefix_hash, rows=rows)
            (HERE/"fourier.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
