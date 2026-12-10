# Compare quadrature.py with Sage's own p-adic L-series at small primes.
# Uses only Sage built-ins (EllipticCurve.padic_lseries), none of this project's code.
# Run with Sage, or with passagemath (passagemath-schemes, -eclib, -graphs):
#     python3 sage_comparison.py
#
# 1) Sage's default: eclib modular symbols, normalized by L(E,1)/Omega_E
#    ("L_ratio"), generator gamma = 1 + p. This is the full-period convention
#    of quadrature.py, so c2 mod p^2 should match exactly.
# 2) Sage's native modular symbols normalized by their period ("period").
#    This differs from the full-period convention by the unit 2, so c2 is
#    expected to be half of quadrature.py's value modulo p^2.
try:
    from sage.all import EllipticCurve, Integers
except ImportError:
    from sage.all__sagemath_schemes import EllipticCurve, Integers

E = EllipticCurve([0, 1, 1, -2, 0])
QUADRATURE = {5: 24, 11: 42, 23: 511}  # quadrature.py, full-period values mod p^2
PRIMES = [(5, 4), (11, 4), (23, 3)]     # (p, Riemann-sum level n)
ok = True
for impl, norm, factor in [("eclib", "L_ratio", 1), ("sage", "period", 2)]:
    print(f"== Sage padic_lseries, implementation={impl}, normalize={norm}")
    for p, n in PRIMES:
        S = E.padic_lseries(p, implementation=impl, normalize=norm).series(n)
        c = [S[i] for i in range(3)]
        R = Integers(p**2)
        c2 = R(c[2])
        expected = R(QUADRATURE[p]) / factor
        prec = c[2].precision_absolute()  # must be >= 2 to know c2 mod p^2
        match = prec >= 2 and c2 == expected and c[0] == 0 and c[1] == 0
        ok &= match
        note = "" if factor == 1 else f" (= quadrature/{factor})"
        print(f"p={p:2d} n={n}: c0={c[0]}, c1={c[1]}; c2 = {c[2]} (precision p^{prec}), c2 mod p^2 = {int(c2)}, "
              f"expected {int(expected)}{note}: {'MATCH' if match else 'DIFFERENT'}")
print("PASS" if ok else "FAIL")
