"""Independent affine group law, point counts, local logs and direct preimages."""
from collections import Counter
import csv
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
BOUND = 10_000
Q = 5


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


class Curve:
    """Y=y+a3/2 gives a long cubic with no xy or linear Y term."""

    def __init__(self, b, coeffs):
        self.b = b
        self.a2, a3, self.a4, a6 = coeffs
        self.shift = a3 * pow(2, -1, b) % b
        self.a6 = (a6 + self.shift**2) % b
        self.roots = {i * i % b: i for i in range((b + 1) // 2)}

    def points(self):
        yield None
        b = self.b
        for x in range(b):
            rhs = (((x + self.a2) * x + self.a4) * x + self.a6) % b
            y = self.roots.get(rhs)
            if y is not None:
                yield x, y
                if y:
                    yield x, b - y

    def count(self):
        b = self.b
        size = 1
        for x in range(b):
            rhs = (((x + self.a2) * x + self.a4) * x + self.a6) % b
            if rhs in self.roots:
                size += 1 if rhs == 0 else 2
        return size

    def add(self, p, r):
        if p is None:
            return r
        if r is None:
            return p
        x, y = p
        z, w = r
        b = self.b
        if x == z:
            if (y + w) % b == 0:
                return None
            slope = (3*x*x + 2*self.a2*x + self.a4) * pow(2*y, -1, b) % b
        else:
            slope = (w-y) * pow((z-x) % b, -1, b) % b
        new_x = (slope*slope - self.a2 - x - z) % b
        return new_x, (slope*(x-new_x)-y) % b

    def multiple(self, p, k):
        acc = None
        while k:
            if k & 1:
                acc = self.add(acc, p)
            p = self.add(p, p)
            k >>= 1
        return acc

    def coordinates(self, p):
        return (p[0], (p[1] - self.shift) % self.b) if p is not None else None

    def point(self, x, y):
        return x % self.b, (y + self.shift) % self.b

    def generator(self, size):
        for point in self.points():
            image = self.multiple(point, size // Q)
            if image is not None:
                options = [self.multiple(image, i) for i in range(1, Q)]
                return min(options, key=self.coordinates)
        raise ArithmeticError("no point with nonzero image")

    def log(self, p, size, gen):
        image = self.multiple(p, size // Q)
        return [self.multiple(gen, i) for i in range(Q)].index(image)


def v5(n):
    if n == 0:
        return float("inf")
    v = 0
    while n % 5 == 0:
        v += 1
        n //= 5
    return v


def order(curve, point, n):
    free = n
    prime_divisors = []
    for d in range(2, isqrt(n) + 1):
        if free % d:
            continue
        prime_divisors.append(d)
        while free % d == 0:
            free //= d
    if free > 1:
        prime_divisors.append(free)
    size = n
    for d in prime_divisors:
        while size % d == 0 and curve.multiple(point, size // d) is None:
            size //= d
    assert curve.multiple(point, size) is None
    return size


def decode(row):
    return {item: int(value) if value != "NA" else None for item, value in row.items()}


def verify():
    with (HERE / "rows.csv").open() as file:
        saved = {int(row["ell"]): decode(row) for row in csv.DictReader(file)}
    visited = set()
    direct = []
    observed_patterns = Counter()
    anchor = saved[19]
    for b in range(19, BOUND + 1, 5):
        if b == 389 or not prime(b) or pow(-7, (b - 1) // 2, b) != b - 1:
            continue
        curve = Curve(b, (1, 1, -2, 0))
        np = curve.count()
        trace = b + 1 - np
        if trace % Q:
            continue
        visited.add(b)
        twist = Curve(b, (-7, 7, -98, -98))
        nt = twist.count()
        assert nt == b + 1 + trace
        gp, gt = curve.generator(np), twist.generator(nt)
        p, s = curve.point(0, 0), curve.point(1, 0)
        u = twist.point(16, 22)
        lp, ls = curve.log(p, np, gp), curve.log(s, np, gp)
        lu = twist.log(u, nt, gt)
        delta = (lp-ls) % Q
        data = {
            "ell": b, "a_ell": trace, "residual_exponent": min(v5(b+1), v5(trace)),
            "n_plus": np, "gp_x": curve.coordinates(gp)[0], "gp_y": curve.coordinates(gp)[1],
            "n_twist": nt, "gt_x": twist.coordinates(gt)[0], "gt_y": twist.coordinates(gt)[1],
            "p": lp, "q": ls, "r_minus": delta, "r_plus": (lp+ls) % Q,
            "u": lu, "order_u": order(twist, u, nt),
        }
        if b == 19:
            data.update({k: None for k in (
                "determinant", "pair_rank", "transverse_ell", "transverse_19",
                "projective_19", "projective_ell")})
        else:
            det = (anchor["p"]*ls - anchor["q"]*lp) % Q
            assert bool(det) == bool(delta)
            data.update({
                "determinant": det, "pair_rank": 1+bool(det), "transverse_ell": bool(delta),
                "transverse_19": bool(delta*lu % Q),
                "projective_19": (-lu * pow(anchor["u"], -1, Q)) % Q if delta else None,
                "projective_ell": 1 if delta else None,
            })
        assert data == saved[b], (b, data, saved[b])
        pattern = (bool(delta), bool(lu))
        # At the specified controls and first instance of each local type, check
        # actual fifth preimages for every rational combination of P,Q and for U.
        if b in {19, 349, 419, 1049, 2789} or (b != 19 and observed_patterns[pattern] == 0):
            images = {curve.multiple(t, Q) for t in curve.points()}
            for i in range(Q):
                for j in range(Q):
                    combination = curve.add(curve.multiple(p, i), curve.multiple(s, j))
                    assert (combination in images) == ((i*lp+j*ls) % Q == 0)
            assert (u in {twist.multiple(t, Q) for t in twist.points()}) == (lu == 0)
            direct.append(b)
        if b != 19:
            observed_patterns[pattern] += 1
    assert visited == set(saved)
    print(f"All columns agree on {len(saved)} admissible rows. "
          f"All 25 plus combinations and the twist fifth-preimage test agree at {direct}.")


if __name__ == "__main__":
    verify()
