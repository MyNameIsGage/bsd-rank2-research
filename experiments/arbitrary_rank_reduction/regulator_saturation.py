"""Recheck all GP saturation witnesses from the printed points by elementary arithmetic."""
import csv
import itertools
from math import isqrt

POINTS = [(6, -1), (4, 3), (5, -2), (8, 7)]
TARGETS = (5, 7, 11, 13, 157, 331)


def check(test, msg):
    if not test:
        raise ValueError(msg)


def rhs(x):
    return x**3 - x*x - 79*x + 289


def order(q):
    # Completing the square gives (2y+x)^2 = 4 rhs(x) + x^2.
    squares = {x*x % q for x in range(1, q)}
    values = ((4*rhs(x) + x*x) % q for x in range(q))
    return 1 + sum(1 if not u else 2 if u in squares else 0 for u in values)


def add(P, Q, q):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u:
        if (y+v+x) % q == 0:
            return None
        s = (3*x*x - 2*x - 79 - y)*pow(2*y+x, -1, q) % q
    else:
        s = (v-y)*pow(u-x, -1, q) % q
    w = (s*s + s + 1 - x - u) % q
    return w, (s*(x-w) - w - y) % q


def mul(n, P, q):
    U = (P[0] % q, P[1] % q)
    V = None
    while n:
        if n & 1:
            V = add(V, U, q)
        U = add(U, U, q)
        n //= 2
    return V


def det(A):
    total = 0
    for perm in itertools.permutations(range(4)):
        v = 1
        for i, j in enumerate(perm):
            v *= A[i][j]*(-1)**sum(k > j for k in perm[:i])
        total += v
    return total


def verify(lines):
    for x, y in POINTS:
        check(y*y+x*y == rhs(x), "point off curve")
    mats = {p: [] for p in TARGETS}
    for text in list(csv.reader(lines))[1:]:
        p, q, m, x, y, *v = map(int, text)
        check(len(v) == 4 and all(0 <= t < p for t in v), text)
        check(q >= 3 and all(q % a for a in range(2, isqrt(q)+1)), text)
        check(234446 % q and p != q and m == order(q) and m % p == 0 and m % (p*p), text)
        T = (x, y)
        check((y*y+x*y-rhs(x)) % q == 0 and mul(p, T, q) is None, text)
        for point, d in zip(POINTS, v):
            check(mul(m//p, point, q) == mul(d, T, q), text)
        mats[p].append(v)
    for p, A in mats.items():
        check(len(A) == 4 and det(A) % p, f"reduction rank for {p}")
    return {p: det(A) % p for p, A in mats.items()}
