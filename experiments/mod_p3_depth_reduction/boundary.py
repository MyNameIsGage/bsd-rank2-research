"""Exact atomic tests for shifted Taylor reduction and sharp freezing."""
from fractions import Fraction
from math import comb, factorial


def require(ok, message):
    if not ok:
        raise ValueError(message)


def residue(x, q):
    return x.numerator * pow(x.denominator, -1, q) % q


def scaled_jet(y, r, scale, q):
    # Coefficients of X^0, X^1, X^2 in binom(y + scale*X, r).
    a, b, c = 1, 0, 0
    for i in range(r):
        a, b, c = (y-i)*a, (y-i)*b+scale*a, (y-i)*c+scale*b
    return tuple(residue(Fraction(v, factorial(r)), q) for v in (a, b, c))


def boundary_tests():
    rows = []
    for p in (3, 5, 7):
        q = p**3
        for r in sorted({1, 2, p-1, p, p+1, 2*p, p*p-1, p*p, p*p+1}):
            m, scale = 0, 1
            while p*scale <= r:
                m, scale = m+1, scale*p
            # Forward differences at 0 suffice through degree r.
            bad = []
            tests = 0
            for y in range(r+1):
                A, B, C = scaled_jet(y, r, scale, q)
                require((comb(y+scale*q, r)-A) % q == 0, "freeze")
                delta = (comb(y+scale*p*p, r)-A) % q
                if delta:
                    bad.append([y, delta])
                for t in range(p*p):
                    u = t*p
                    require((A+B*u+C*u*u-comb(y+scale*u, r)) % q == 0, "jet")
                    tests += 1
            require(bad and bad[0][1] % (p*p) == 0, "missing sharpness witness")
            # The transform p^2*T^r has raw moments p^2*r!*S(j,r).
            masses = [p*p*(-1)**(r-i)*comb(r, i) for i in range(r+1)]
            moments = [sum(w*i**j for i, w in enumerate(masses)) for j in range(r+1)]
            require(not any(moments[:-1]) and moments[r] == p*p*factorial(r), "moments")
            require((moments[r] % q == 0) == (r >= p), "factorial loss")
            rows.append(dict(p=p, r=r, freezing_depth=m+4,
                             shallower_y_and_delta=bad[0], jet_tests=tests,
                             atomic_c_r=masses[-1], atomic_M_r=moments[r] % q))
    return rows
