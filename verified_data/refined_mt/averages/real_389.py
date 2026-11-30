"""Outward-rounded bounds for the real BSD calculation, using Python integers.

Replay of the archived 389a1 certificate. All interval endpoints are integer multiples
of 10^-350. The analytic quadrature and series tail bounds are derived in
README.md. The only transcendental primitives used by the bounds
are Decimal.ln and Decimal.exp, which Python specifies as correctly rounded.
"""

from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from math import isqrt
import json

N = 389


def cubic(x):
    return x ** 3 + x ** 2 - 2 * x


def trace(p):
    # Count the point at infinity as well, including for the singular cubic.
    multiplicities = [0] * p
    for y in range(p):
        multiplicities[(y * y + y) % p] += 1
    return p - sum(multiplicities[cubic(x) % p] for x in range(p))


def eigenvalues(bound):
    smallest = list(range(bound + 1))
    for p in range(2, isqrt(bound) + 1):
        if smallest[p] == p:
            for n in range(p * p, bound + 1, p):
                if smallest[n] == n:
                    smallest[n] = p
    primes = {p: trace(p) for p in range(2, bound + 1) if smallest[p] == p}
    a = [0, 1] + [0] * (bound - 1)
    for n in range(2, bound + 1):
        p = smallest[n]
        q = n // p
        a[n] = primes[p] * a[q]
        if p != N and q % p == 0:
            a[n] -= p * a[q // p]
    return a, primes

PLACES = 350
S = 10**PLACES


@dataclass(frozen=True)
class I:
    lo: int
    hi: int

    def __post_init__(self):
        assert self.lo <= self.hi

    def __add__(self, other):
        return I(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return I(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        prods = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return I(min(prods)//S, -(-max(prods)//S))

    def __truediv__(self, other):
        assert other.lo > 0
        bounds = [(x*S, y) for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return I(min(n//d for n, d in bounds), max(-(-n//d) for n, d in bounds))

    def times(self, n):
        a, b = n*self.lo, n*self.hi
        return I(min(a, b), max(a, b))

    def over(self, d):
        assert d > 0
        return I(self.lo//d, -(-self.hi//d))

    def mag(self):
        upper = max(abs(self.lo), abs(self.hi))
        lower = 0 if self.lo <= 0 <= self.hi else min(abs(self.lo), abs(self.hi))
        return I(lower, upper)

    def sqrt(self):
        assert self.lo >= 0
        upper = isqrt(self.hi*S)
        return I(isqrt(self.lo*S), upper + int(upper*upper < self.hi*S))

    def transcendental(self, name):
        with localcontext() as ctx:
            ctx.prec = PLACES + 24
            # scaleb converts integer endpoints exactly at this precision for
            # this calculation (the largest integer part is less than 10^7).
            def at(x):
                return getattr(Decimal(x).scaleb(-PLACES), name)()
            lo = at(self.lo).next_minus().scaleb(PLACES)
            hi = at(self.hi).next_plus().scaleb(PLACES)
            return I(int(lo.to_integral_value(rounding="ROUND_FLOOR")),
                     int(hi.to_integral_value(rounding="ROUND_CEILING")))

    def digits(self, places=84):
        unit = 10**(PLACES-places)
        def fmt(n):
            sign = "-" if n < 0 else ""
            whole, frac = divmod(abs(n), 10**places)
            return f"{sign}{whole}.{frac:0{places}d}"
        return [fmt(self.lo//unit), fmt(-(-self.hi//unit))]


def exact(n):
    return I(n*S, n*S)


def atan_recip(d):
    acc = exact(0)
    power = d
    for k in range(320):
        term = exact(1).over((2*k+1)*power)
        acc = acc+term if k%2 == 0 else acc-term
        power *= d*d
    tail = exact(1).over(641*power)
    return I(acc.lo, acc.hi+tail.hi)


def real_period(pi):
    def root(left, right):
        def sign(x):
            return 4*((x+1)*x-2)*x+1 > 0
        left, right = Fraction(left), Fraction(right)
        left_sign = sign(left)
        for _ in range(350):
            mid = (left+right)/2
            if sign(mid) == left_sign:
                left = mid
            else:
                right = mid
        return I(left.numerator*S//left.denominator,
                 -(-right.numerator*S//right.denominator))
    e3, e2, e1 = root(-3,-2), root(0, Fraction(1,2)), root(Fraction(1,2),1)
    a, b = (e1-e3).sqrt(), (e1-e2).sqrt()
    for _ in range(8):
        a,b = (a+b).over(2), (a*b).sqrt()
    return pi.times(2)/I(b.lo, a.hi)


def canonical_height(x):
    def norm(a, b):
        x, y = a.mag(), b.mag()
        return I(max(x.lo,y.lo), max(x.hi,y.hi))
    a, b = exact(x), exact(1)
    scale = norm(a,b)
    total = scale.transcendental("ln")
    a, b = a/scale, b/scale
    for n in range(1,156):
        aa, ab, bb = a*a, a*b, b*b
        a, b = (aa*aa + (aa*bb).times(4) - (ab*bb).times(2) + (bb*bb).times(3),
                (aa*ab).times(4) + (aa*bb).times(4) - (ab*bb).times(8) + bb*bb)
        scale = norm(a,b)
        total = total + scale.transcendental("ln").over(4**n)
        a, b = a/scale, b/scale
    tail = exact(17).transcendental("ln").over(3*4**155)
    return I(total.lo, total.hi+tail.hi)


def mellin_interval(a, pi):
    c = pi.times(2)/exact(389).sqrt()
    total = exact(0)
    for k in range(1,321):
        u = exact(k).over(40)
        t = u.transcendental("exp")
        decay = c*t
        q = decay.times(-1).transcendental("exp")
        # Bound all uncomputed n by |a_n| <= 2n. The first omitted
        # exponential has exponent less than -310 for every lattice point.
        last = (310*S)//decay.lo + 1
        assert last < len(a)
        val = exact(0)
        for n in range(last,0,-1):
            val = (val+exact(a[n]))*q
        total = total + u*u*t*val
    estimate = (c*total).over(40)
    error = 10**(PLACES-99)
    return I(estimate.lo-error, estimate.hi+error)


def certify(coefficients=None):
    a = coefficients if coefficients is not None else eigenvalues(5000)[0]
    pi = atan_recip(5).times(16)-atan_recip(239).times(4)
    omega = real_period(pi)
    hp,hq,hs = [canonical_height(x) for x in (0,1,-2)]
    cross = (hs-hp-hq).over(2)
    reg = hp*hq-cross*cross
    coefficient = mellin_interval(a,pi)
    ratio = coefficient/(reg*omega)
    assert coefficient.lo > 0 and ratio.lo <= S <= ratio.hi
    assert ratio.hi - ratio.lo < 10**(PLACES-90)
    data = {"regulator":reg, "full_real_period":omega,
            "second_taylor_coefficient":coefficient, "analytic_Sha_ratio":ratio}
    return {key: value.digits() for key,value in data.items()}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print(json.dumps(certify(), indent=2))
