"""Verify complete splitting independently using two explicit q-torsion points.

The seed multiplier uses PARI's recorded cardinality to find small torsion
points. The certificate for the resulting basis uses just the curve law and
integer primality checks. No point count is assumed in that verification.
"""
import argparse
import json
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


def prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % divisor for divisor in range(3, isqrt(n) + 1, 2))


def square_root(a, p):
    """Tonelli–Shanks, returning None for a quadratic nonresidue."""
    a %= p
    if not a:
        return 0
    if pow(a, (p-1)//2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p+1)//4, p)
    odd, power = p-1, 0
    while odd % 2 == 0:
        odd //= 2
        power += 1
    nonresidue = 2
    while pow(nonresidue, (p-1)//2, p) == 1:
        nonresidue += 1
    c = pow(nonresidue, odd, p)
    t, x = pow(a, odd, p), pow(a, (odd+1)//2, p)
    while t != 1:
        s, i = t, 0
        while s != 1:
            s = s*s % p
            i += 1
        b = pow(c, 1 << (power-i-1), p)
        x, c = x*b % p, b*b % p
        t, power = t*c % p, i
    return x


def add(A, B, p):
    if A is None:
        return B
    if B is None:
        return A
    x, y = A
    u, v = B
    if x == u:
        if (y+v+1) % p == 0:
            return None
        slope = (3*x*x+2*x-2) * pow(2*y+1, -1, p) % p
    else:
        slope = (v-y) * pow(u-x, -1, p) % p
    z = (slope*slope-1-x-u) % p
    return z, (slope*(x-z)-y-1) % p


def mul(A, n, p):
    result = None
    while n:
        if n % 2:
            result = add(A, result, p)
        A = add(A, A, p)
        n //= 2
    return result


def find_basis(q, p, order):
    cofactor = order
    exponent_bound = 0
    while cofactor % q == 0:
        cofactor //= q
        exponent_bound += 1
    if exponent_bound < 2 or abs(p+1-order) > isqrt(4*p):
        raise ValueError("Reported order violates necessary splitting or Hasse bounds")
    first, line = None, set()
    for x in range(p):
        root = square_root(4*(x*x*x+x*x-2*x)+1, p)
        if root is None:
            continue
        y = ((min(root, (-root) % p)-1)*((p+1)//2)) % p
        T = mul((x, y), cofactor, p)
        if T is None:
            continue
        for _ in range(exponent_bound):
            following = mul(T, q, p)
            if following is None:
                break
            T = following
        else:
            raise ValueError("Reported cardinality does not annihilate the test point")
        if first is None:
            first = T
            line = {mul(T, i, p) for i in range(q)}
        elif T not in line:
            return [list(first), list(T)]
    raise ArithmeticError("No basis found")


def verify(q, p, coordinates):
    assert prime(q) and prime(p) and p not in (389, q) and (p-1) % (q*q) == 0
    A, B = map(tuple, coordinates)
    for T in (A, B):
        x, y = T
        assert 0 <= x < p and 0 <= y < p
        assert (y*y+y-x*x*x-x*x+2*x) % p == 0
        assert mul(T, q, p) is None
    line = {mul(A, i, p) for i in range(q)}
    assert len(line) == q and B not in line


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to enable all certificate checks.")
    name = HERE / "split_bases.json"
    receipts = [HERE / "split_first.json", *sorted(HERE.glob("split_after_*.json"))]
    if (HERE / "split_107.json").is_file():
        receipts.append(HERE / "split_107.json")
    expected = {}
    for file in receipts:
        for row in json.loads(file.read_bytes()):
            for hit in row["hits"]:
                key = (row["q"], hit["r"])
                if key in expected:
                    raise ValueError("Duplicate split prime in the search receipts")
                expected[key] = hit["r"]+1-hit["trace"]
    if args.generate:
        bases = []
        for (q, p), order in sorted(expected.items()):
            coordinates = find_basis(q, p, order)
            verify(q, p, coordinates)
            bases.append({"q": q, "r": p, "basis": coordinates})
        name.write_text(json.dumps(bases, indent=2) + "\n", encoding="utf8")
    else:
        bases = json.loads(name.read_bytes())
        assert sorted((row["q"], row["r"]) for row in bases) == sorted(expected)
        for record in bases:
            verify(record["q"], record["r"], record["basis"])
    print(f"Verified independent rational q-torsion points at {len(bases)} split primes.")


if __name__ == "__main__":
    main()
