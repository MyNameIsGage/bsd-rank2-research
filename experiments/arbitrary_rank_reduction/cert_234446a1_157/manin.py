"""Complete the Manin table at 2 * 117223 using only small Fourier cusps."""
from collections import defaultdict
import csv
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import symbols
from symbols import check, key, walk

L = 117223
W = L+1
BOUND = isqrt(L)
check(symbols.N == 2*L and (BOUND+1)**2 > L, "level and short-lift bound")


def digest(a):
    return sha256(np.asarray(a, dtype="<i4").tobytes()).hexdigest()


def short_edges():
    """Supply parity 0 (even,odd) by direct lifts or their W_2 images."""
    best = {}
    for d in range(BOUND+1):
        inv = pow(d, -1, L) if d else 0
        for c in range(-BOUND, BOUND+1):
            if gcd(c, d) != 1:
                continue
            z = c*inv % L if d else L
            y = 2*d if c % 2 else d
            item = max(abs(c), y), c, y
            if z not in best or item < best[z]:
                best[z] = item
    check(len(best) == W, "incomplete short lifts")
    for z in range(W):
        _, c, d = best[z]
        a = pow(d, -1, abs(c)) if c else 1
        b = (a*d-1)//c if c else 0
        check(a*d-b*c == 1, "short edge determinant")
        yield c % 2, key(a, c), key(b, d)


def permutations(q):
    # On P^1(F_q), q stands for infinity.
    def ratio(c, d):
        return (c*pow(d, -1, q)) % q if d % q else q
    def perm(f):
        return np.array([ratio(*f(z, 1)) for z in range(q)] + [ratio(*f(1, 0))])
    return (perm(lambda c, d: (d, -c)), perm(lambda c, d: (d, -c-d)),
            perm(lambda c, d: (-c, d)), perm(lambda c, d: (c, 2*d)))


def complete(edges, s):
    # Parity indices 0, 1, 2 correspond to EO, OO, OE respectively.
    table = np.empty((3, W), dtype=np.int32)
    S, T, neg, half = permutations(L)
    table[0] = [s[end]-s[start] for _, start, end in edges]
    table[2] = -table[0, S]
    table[1] = -table[2, T]-table[0, T[T]]
    s2, t2, n2, _ = permutations(2)
    for i in range(3):
        check(np.all(table[i]+table[s2[i], S] == 0), "S")
        check(np.all(table[i]+table[t2[i], T]+table[t2[t2[i]], T[T]] == 0), "Manin cycle")
        check(np.array_equal(table[i], table[n2[i], neg]), "real part")
    check(np.array_equal(table[0], table[2, half]), "W2")
    return table


def build(lib, gp):
    edges = list(short_edges())
    needed = defaultdict(set)
    # Include the original normalization and T_3 tests in symbols.extract.
    for m in (1, 3, 5, 7, 9, 13, 21, 27):
        needed[m].update(a for a in range(m//2+1) if gcd(a, m) == 1)
    for _, start, end in edges:
        for a, m in (start, end):
            if m:
                needed[m].add(a)
    original = symbols.requests
    try:
        symbols.requests = lambda: needed
        s, stats, an_hash = symbols.extract(gp, lib)
    finally:
        symbols.requests = original
    table = complete(edges, s)
    return table, dict(classes=table.size, bound=BOUND, w2_lifts=sum(x[0] for x in edges),
                       cusp_count=len(s)-1, max_denominator=max(needed),
                       max_terms_used=max(t[2] for t in stats), ellan_terms=symbols.MAX_TERMS,
                       ellan_sha256=an_hash, manin_sha256=digest(table),
                       max_residual_trillionths=max(t[-1] for t in stats),
                       min_edge=int(table.min()), max_edge=int(table.max())), stats


def compare(lib, args):
    # The older cusp file is a holdout. It never supplies a symbol to the table.
    with (HERE.parent/"symbols.csv").open(encoding="ascii") as f:
        for count, row in enumerate(csv.DictReader(f), 1):
            a, m, s = [int(row[k]) for k in ("a", "m", "s")]
            check(lib.cusp(a, m, *args) == s, ("old Fourier cusp", row))
    check(count == 6244, "control count")
    return count
