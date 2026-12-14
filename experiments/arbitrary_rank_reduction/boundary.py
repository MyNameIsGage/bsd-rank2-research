"""Exact finite measures and the next three degrees of the rank-four measure."""
from fractions import Fraction
from math import comb, factorial
import csv
import json
import sys

from symbols import AP, HERE, check, key


def residue(x, m):
    return x.numerator*pow(x.denominator, -1, m) % m


def reciprocal(Q, r):
    """Truncated L = QT/((1+T)^Q-1), over Q."""
    z = [Fraction(1)]
    for n in range(1, r+1):
        z.append(-sum(Fraction(comb(Q, i+1), Q)*z[n-i] for i in range(1, n+1)))
    return z


def order_examples(p):
    Q = p*p
    results = []
    for r in sorted({*range(1, p), p, p+1, 2*p-1, 2*p, Q-1, Q, Q+1}):
        # Atomic measure on logarithm coordinates with transform (1+T)^k T^r.
        k = Q-(r//p)*p if p <= r < Q else 0
        masses = [0]*Q
        raw = [0]*(r+1)
        for j in range(r+1):
            weight = (-1)**(r-j)*comb(r, j)
            masses[(k+j)%Q] += weight
            for degree in range(r+1):
                raw[degree] += weight
                weight *= k+j
        check(not any(raw[:-1]) and raw[-1] == factorial(r), ("finite differences", p, r))
        C = [sum(mass*comb(i, d) for i, mass in enumerate(masses)) for d in range(r+1)]
        L = reciprocal(Q, r)
        corrected = residue(sum(L[r-i]*C[i] for i in range(r+1)), Q)
        check(corrected == 1 and (C[r]%Q == 1) == (r < p), ("order example", p, r))
        # The projection can lose the digit if only p^2 mass residues are retained.
        if r >= p:
            t = (r-1)//(p-1)
            j = t*(p-1)
            check(all((x*p**(t-1)).denominator % p for x in L[:j]), "integral truncation")
            check(residue(L[j]*p**(t+1), Q) in range(p, Q, p), "precision witness")
        results.append(dict(p=p, r=r, shift=k, lower_moments_zero=True,
                            naive=C[r]%Q, corrected=corrected))
    return results


def evaluate(p, symbols):
    """Use one extra mass digit at depth three. Test on degrees p,...,p+2."""
    R, Q = p+2, p*p
    s = lambda a, d: symbols[key(a, d)]
    a = AP[p]
    alpha = a
    for _ in range(2):
        alpha = (a-p*pow(alpha, -1, p**3)) % p**3
    check((alpha**2-a*alpha+p)%p**3 == 0, "unit root")
    ia = pow(alpha, -1, p**3)
    eta = {}
    for j in range(1, p):
        x = pow(j, p**3, p**4)
        for y in range(p**3):
            eta[x] = y
            x = x*(1+p) % p**4
    check(len(eta) == (p-1)*p**3, "depth-four logs")

    def mu(x, d):
        return ((ia**d*s(x, p**d)-ia**(d+1)*s(x, p**(d-1))) *
                pow(2, -1, p**3)) % p**3

    C, direct, shifted, naive = ([0]*(R+1) for _ in range(4))
    packets = 0
    for b in range(1, p**3):
        if b%p == 0:
            continue
        mass, y = mu(b, 3), eta[b]
        children = [(eta[b+t*p**3], mu(b+t*p**3, 4)) for t in range(p)]
        check((sum(u for _, u in children)-mass) % p**3 == 0, "additivity")
        S = sum(t*s(b+t*p**3, p**4) for t in range(p))
        for r in range(R+1):
            C[r] += comb(y%Q, r)*mass
            naive[r] += comb(y, r)*mass
            direct[r] += sum(comb(z, r)*u for z, u in children)
            if r >= p:
                # p F'_r(y) mod p for p <= r <= p+2.
                linear = p*ia**4*pow(2*b, -1, p)*comb(y, r-p)*S
                term = comb(y, r)*mass+linear
                check((term-sum(comb(z, r)*u for z, u in children))%Q == 0, ("shift", p, b, r))
                shifted[r] += term
                packets += 1
    check(all(x%p**3 == 0 for x in direct[:4]) and C[0]%p**3 == 0, "lower coefficients")
    C = [i % p**3 for i in C]
    C[0] = 0
    L = reciprocal(Q, R)
    # c0..c3 were also checked mod p^3 directly. For r<=p+2 the
    # remaining coefficients of L used in the back substitution are integral.
    recovered = [0]*4
    for r in range(4, R+1):
        LC = sum(L[r-i]*C[i] for i in range(1, r+1))
        recovered.append(residue(LC-sum(L[r-i]*recovered[i] for i in range(4, r)), Q))
    check(recovered == [x%Q for x in direct], ("finite quotient", p, recovered, direct))
    return dict(p=p, degrees=[p,p+1,p+2], shifted_parents_checked=packets,
                lower_c0_to_c3_mod_p3=[x % p**3 for x in direct[:4]],
                ordinary_integer_reps=[x%Q for x in naive[p:]],
                canonical_log_reps=[x%Q for x in C[p:]],
                direct_depth4=[x%Q for x in direct[p:]],
                shifted_linear=[x%Q for x in shifted[p:]], corrected_depth3=recovered[p:])


def main():
    with (HERE/"symbols.csv").open() as stream:
        symbols = {(int(x["a"]), int(x["m"])): int(x["s"]) for x in csv.DictReader(stream)}
    data = dict(exact_order=[row for p in (5,7,11) for row in order_examples(p)],
                rank4_higher_coefficients=[evaluate(p,symbols) for p in (5,7)])
    print(data["rank4_higher_coefficients"])
    content = json.dumps(data, indent=2)+"\n"
    path = HERE/"boundary.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(content, encoding="ascii", newline="\n")
    else:
        check(path.read_text(encoding="ascii") == content, "boundary receipt")


if __name__ == "__main__":
    main()
