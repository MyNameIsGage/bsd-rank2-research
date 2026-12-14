\\ p-adic BSD product 2*eps_p*R_gamma (Tam = 2, torsion 1) for 234446a1, printed as p-adic numbers.
\\ R_gamma = ellpadicregulator(E,p,n,P) / log_p(1+p)^4.  Compare to c_4 from small_primes.json / p157.json.
E = ellinit([1,-1,0,-79,289]); P = [[6,-1],[4,3],[5,-2],[8,7]];
{
foreach([5,7,11,13,157], p,
  my(n = 6, ap = ellap(E,p), a, eps, L, Rg);
  a = [r | r <- polrootspadic(x^2 - ap*x + p, p, n), valuation(r,p) == 0][1];
  eps = (1 - 1/a)^2; L = log(1 + p + O(p^n));
  Rg = ellpadicregulator(E, p, n, P) / L^4;
  print("p=", p, " a_p=", ap, "  v(eps)=", valuation(eps,p), "  R_gamma=", Rg + O(p^(valuation(Rg,p)+2)),
        "  2*eps*R_gamma=", 2*eps*Rg + O(p^(valuation(2*eps*Rg,p)+2))));
}
quit
