/* Local data of 53295337.a1 at q = 3, new code (Claude, 2026-12-01).
   Eligible primes l <= 120: good, l = 1 mod 3, E(F_l)[3] cyclic of order 3^v >= 3 (one-dimensional).
   For each: rows (x_P, x_Q) of P=(0,3), Q=(8,31) in E(F_l)/3 relative to the first group generator H, and the
   Tate weight b = log_{g^((l-1)/3)} of the reduced Tate pairing of ([#D/3]H, H) (g = least primitive root). */
E = ellinit([1,-1,0,94,9]); N = ellglobalred(E)[1]; q = 3;
pts = [[0,3],[8,31]];
print("N=", N, "  isprime(N)=", isprime(N), "  rank bounds ", ellrank(E)[1..2], "  points on curve ", [ellisoncurve(E, P) | P <- pts]);
S = ellsaturation(E, pts, 1000);
print("saturated basis (p < 1000): ", S, "   index-change det of heights ", matdet(ellheightmatrix(E, S)) / matdet(ellheightmatrix(E, pts)));
row(l) =
{
  my(G = ellinit(E, l), Nn = ellcard(G), v = valuation(Nn, q), cyc = G.cyc, gens = G.gen, H, h, Hq, xs, T, t, z, b);
  if (v == 0 || (#cyc == 2 && cyc[2] % q == 0), return(0));
  H = gens[1]; h = Nn / q^v; Hq = ellmul(G, H, h);
  xs = apply(X -> elllog(G, ellmul(G, X, h), Hq, q^v) % q, pts);
  T = ellmul(G, H, Nn / q);
  t = elltatepairing(G, T, H, q); if (t^q != 1, t = t^((l - 1) / q));
  z = Mod(lift(znprimroot(l)), l)^((l - 1) / q);
  b = znlog(t, z, q) % q;
  [l, xs[1], xs[2], b, cyc];
}
{
  my(el = List());
  forprime (l = 2, 120, if (N % l == 0 || l % 3 != 1, next); my(r = row(l)); if (r != 0, listput(el, r)));
  foreach(el, r, print("ROW ", r));
  print("eligible <= 100: ", select(l -> l <= 100, apply(r -> r[1], Vec(el))));
}
quit
