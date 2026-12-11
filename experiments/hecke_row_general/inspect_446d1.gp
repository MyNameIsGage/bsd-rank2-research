\\ Step 2: Inspect 446d1 Manin symbols, integrality, symmetry, and period normalization vs mspadicseries
default(parisizemax, 1000000000);
{
E = ellinit([1, -1, 0, -4, 4]);
N = ellglobalred(E)[1];
c_inf = if(E.disc > 0, 2, 1);
Tam = ellglobalred(E)[3];
[M, S] = msfromell(E, 1);
printf("446d1: N=%d, disc=%d, c_inf=%d, Tam=%d\n", N, E.disc, c_inf, Tam);

\\ Build all 672 canonical representatives for N = 446 = 2 * 223
\\ Divisors of 446: [1, 2, 223, 446]
divs = divisors(N);
vals = List();
mats = List();
for(di = 1, #divs,
  my(g = divs[di], m = N / g);
  for(r = 0, m - 1,
    my(a, b, c, d, p1, p2);
    if(g == 1,
      a = 0; b = -1; c = 1; d = r;
      p1 = 0; p2 = if(r == 0, oo, -1/r);
    , if(g == N,
      a = 1; b = 0; c = 0; d = 1;
      p1 = oo; p2 = 0;
    ,
      \\ Find d in [0, N-1] with d == 1 (mod g) and d == r (mod m)
      my(d0 = lift(chinese(Mod(1, g), Mod(r, m))));
      my(k = (d0 - 1) / g);
      a = 1; b = k; c = g; d = d0;
      p1 = 1 / g; p2 = k / d0;
    ));
    if(a*d - b*c != 1, error("det != 1"));
    listput(mats, [a, b, c, d]);
    listput(vals, mseval(M, S, [p1, p2]));
  );
);
vvec = Vec(vals);
den = denominator(vvec);
iv = den * vvec;
printf("psi(446) = %d | common_denominator = %d | min = %d | max = %d\n",
  #vvec, den, vecmin(iv), vecmax(iv));

\\ Check even symmetry s({oo, -a/b}) == s({oo, a/b})
sym_ok = 1;
for(b = 2, 20,
  for(a = 1, b - 1,
    if(gcd(a, b) == 1,
      my(s1 = mseval(M, S, [oo, a/b]), s2 = mseval(M, S, [oo, -a/b]));
      if(s1 != s2, sym_ok = 0; printf("Symmetry fail at %d/%d: %Ps vs %Ps\n", a, b, s1, s2));
    );
  );
);
printf("Even symmetry s({oo,-r}) == s({oo,r}): %d\n", sym_ok);

\\ Compute PARI mspadicseries c_2 mod p^2 for p = 7, 11, 13 (connected period Omega_0)
\\ and compare to p-adic BSD: (Tam * (1 - alpha^-1)^2 * R_gamma)
B = [[2, 0], [1, 0]];
for(pi = 1, 3,
  my(p = [7, 11, 13][pi], q = p^2);
  my(Mp = mspadicinit(M, p, 5, 0));
  my(mu = mspadicmoments(Mp, S));
  my(L = mspadicseries(mu));
  my(c0 = polcoef(L, 0), c1 = polcoef(L, 1), c2 = polcoef(L, 2));
  my(c2_conn = lift(Mod(lift(c2), q)));
  my(c2_full = (c2_conn * lift(Mod(1/2, q))) % q);
  my(R = ellpadicregulator(E, p, 6, B) / log(1 + p + O(p^14))^2);
  my(ap = ellap(E, p));
  my(rts = polrootspadic(x^2 - ap*x + p, p, 10));
  my(al = if(valuation(rts[1], p) == 0, rts[1], rts[2]));
  my(bsd = Tam * (1 - 1/al)^2 * R);
  my(bsd_mod = lift(Mod(lift(bsd), q)));
  printf("p=%2d | ap=%3d | v(c2)=%d | c2_conn_mod_p2=%3d | c2_full_mod_p2=%3d | Tam*eul*R_mod_p2=%3d | match_full=%d\n",
    p, ap, valuation(c2, p), c2_conn, c2_full, bsd_mod, c2_full == bsd_mod);
);
}
quit(0);
