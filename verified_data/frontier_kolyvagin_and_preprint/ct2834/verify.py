"""Exact sigma-height control and finite-disk arithmetic at p=5 (standard library)."""
from fractions import Fraction
from math import isqrt
from pathlib import Path
from time import monotonic

a1, a2, a3, a4, a6 = (1, 0, 0, -607, 5721)
start = monotonic()


def add(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u:
        if y + v + a1*x + a3 == 0:
            return None
        slope = (3*x*x + 2*a2*x + a4 - a1*y) / (2*y + a1*x + a3)
    else:
        slope = (y-v)/(x-u)
    intercept = y - slope*x
    z = slope*slope + a1*slope - a2 - x - u
    return z, -(slope + a1)*z - intercept - a3


def multiply(n, P):
    acc = None
    while n:
        if n & 1:
            acc = add(acc, P)
        P = add(P, P)
        n >>= 1
    return acc


def mod25(f):
    return f.numerator * pow(f.denominator, -1, 25) % 25


def height(P):
    m = 36
    x, y = multiply(m, P)
    assert y*y + a1*x*y + a3*y == x**3 + a2*x*x + a4*x + a6
    e = isqrt(x.denominator)
    assert e*e == x.denominator
    t = -x/y
    assert mod25(t) % 5 == 0
    # sigma(t) = t + (a1/2)t^2 + O(t^3).  Its quotient by t is integral.
    unit = mod25(e / (t * (1+a1*t/2)))
    assert unit % 5
    # log(unit)/log(6) = (unit^4-1)/(4*5) mod 5.
    gamma_log = (pow(unit, 4, 25)-1)//5 * pow(4, -1, 5)
    return 2 * gamma_log * pow(m*m, -1, 5) % 5


def main():
    P = tuple(map(Fraction, (-10, 109)))
    Q = tuple(map(Fraction, (-28, 45)))
    diag1, diag2, sum_height = map(height, (P, Q, add(P, Q)))
    offdiag = (sum_height-diag1-diag2) * pow(2, -1, 5) % 5
    det = (diag1*diag2-offdiag**2) % 5
    assert [diag1,offdiag,diag2,det] == [1,4,0,4]
    print(f"Exact sigma control: Gram [{diag1},{offdiag};{offdiag},{diag2}], det={det} mod 5")
    measurement = Path(__file__).with_name("vertical.txt").read_text(encoding="ascii").splitlines()
    import ast
    from math import comb
    a, mass, divided_constant, disks, coefficients = ast.literal_eval(
        next(line.removeprefix("measure ") for line in measurement if line.startswith("measure ")))
    moments = [sum(comb(j,i)*disk for j,disk in enumerate(disks)) % 5 for i in range(5)]
    epsilon = (1-pow(a,-1,5))**2
    assert mass % 25 == 0 and divided_constant == mass//25*epsilon % 5
    assert moments == coefficients and moments[:3] == [0,0,4]
    square = (divided_constant * pow(moments[2],-1,5) * 2**2 * det) % 5
    assert square == 1
    print(f"CT numerator squared = {square} mod 5 (ratio from ordinary coefficients)")
    assert monotonic()-start < 75


if __name__ == "__main__":
    main()
