\\ External checks for the 16231 result, using only PARI/GP built-in functions.
\\ None of the project's own code or data is used here.
\\ Run from any folder:  gp -fq external_checks.gp
\\ Tested with PARI/GP 2.15.4. Needs about 6 GB of PARI stack for p = 23.
\\
\\ 1) At p = 5, 11, 23: the T^2 coefficient of the p-adic L-series from PARI's
\\    overconvergent modular symbols (mspadicseries). Halved, it should equal
\\    the full-period value from quadrature.py: 24, 42, 511.
\\ 2) At p = 16231: the algebraic side of the p-adic BSD formula from PARI's
\\    ellpadicregulator. If Sha[p] = 1, the formula predicts
\\    c2 = (1 - 1/alpha)^2 * R_gamma = 9534 p + O(p^2), the value computed
\\    by quadrature.py from modular symbols alone.
default(parisizemax, 6000000000);
E = ellinit([0,1,1,-2,0]);
[M, phi] = msfromell(E, 1);
print("PARI/GP ", version());
{
  foreach([[5,24],[11,42],[23,511]], v,
    my(p = v[1], mu, c);
    mu = mspadicmoments(mspadicinit(M, p, 3), phi);
    c = polcoef(truncate(mspadicseries(mu)), 2);
    print("p=", p, ": overconvergent c2 (full period) mod p^2 = ",
          lift(Mod(c/2, p^2)), ", quadrature.py gives ", v[2]));
}
{
  my(p = 16231, n = 5, ap = ellap(E, p), al, Rg, X);
  al = select(z -> valuation(z, p) == 0, polrootspadic(x^2 - ap*x + p, p, n))[1];
  Rg = ellpadicregulator(E, p, n, [[0,0],[1,0]]) / log(1 + p + O(p^n))^2;
  X = (1 - 1/al)^2 * Rg;
  print("p=16231: v_p(R_gamma) = ", valuation(Rg, p),
        ", (1-1/alpha)^2 R_gamma = ", lift(Mod(truncate(X/p), p)), " p + O(p^2)",
        ", quadrature.py gives 9534 p");
}
quit;
