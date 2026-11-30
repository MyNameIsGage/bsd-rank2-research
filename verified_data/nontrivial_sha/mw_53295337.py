"""Certify full saturation of (0,3), (8,31) using a bounded point search."""

import json
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path


# Homogeneous x-duplication on [1,-1,0,94,9], coefficients in descending
# powers of X. The two forms send (X,Z) to (X(2P),Z(2P)).
FORMS = [[1, 0, -188, -72, 8863], [0, 4, -3, 376, 36]]
UPPER = max(sum(map(abs, f)) for f in FORMS)
LOWER = F(1, 64)


def evaluate(f, x, z):
    return sum(c * x ** (4-i) * z ** i for i, c in enumerate(f))


def lower_on_chart(forms, left=F(-1), right=F(1)):
    """Exact midpoint and global derivative bound for each chart polynomial."""
    mid = (left + right) / 2
    for f in forms:
        slope = sum((4-i) * abs(c) for i, c in enumerate(f))
        if abs(evaluate(f, mid, 1)) - slope * (right-left) / 2 >= LOWER:
            return 1
    assert right-left > F(1, 2**24)
    return lower_on_chart(forms, left, mid) + lower_on_chart(forms, mid, right)


def square_rational(x):
    if x < 0:
        return None
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    return F(a, b) if a*a == x.numerator and b*b == x.denominator else None


def bounded_points():
    found = set()
    for b in range(1, 101):
        for a in range(-100, 101):
            if gcd(a, b) != 1:
                continue
            x = F(a, b)
            d = square_rational(4*x**3 - 3*x**2 + 376*x + 36)
            if d is not None:
                found.update((x, (-x+y)/2) for y in (d, -d))
    return found


def main():
    leaves = [lower_on_chart(FORMS), lower_on_chart([f[::-1] for f in FORMS])]
    sizes = []
    for x in (0, 8):
        a, b = x, 1
        for _ in range(3):
            a, b = (evaluate(f, a, b) for f in FORMS)
            assert gcd(a, b) == 1
        size = max(abs(a), abs(b))
        assert size**3 * UPPER * 3**576 < 8**576  # e > 8/3
        sizes.append(size)
    # y = m*x+3 goes through P and Q. Vieta gives the third intersection.
    m = F(31-3, 8)
    x3 = m*m + m + 1 - 8
    pts = [(F(0), F(3)), (F(8), F(31)), (x3, m*x3+3)]
    signed = set(pts) | {(x, -y-x) for x, y in pts}
    assert bounded_points() == signed
    result = dict(naive_height_limit=100, duplication_lower=str(LOWER),
                  duplication_upper=UPPER, chart_intervals=leaves,
                  naive_heights_of_eight_times_generators=sizes,
                  enumerated_points=[[str(x), str(y)] for x, y in sorted(signed)])
    Path(__file__).with_name("mw_53295337.json").write_bytes(
        (json.dumps(result, indent=2) + "\n").encode("ascii"))
    print("All six affine points up to naive height 100 lie in the generated subgroup.")


if __name__ == "__main__":
    main()
