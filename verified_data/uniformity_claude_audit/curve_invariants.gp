/* Invariants of candidate curves for the blind split-prime test.
   Computes only arithmetic/analytic invariants. No modular symbol, msinit,
   msfromell or ray sum is created here (pre-registration discipline). */
default(parisizemax, 4*10^9);
default(realprecision, 60);

/* Serre's criteria (Serre 1972, Prop. 19) for image containing SL2(F_l), l >= 5. */
serre_full(E, l, N) =
{
  my(w1 = 0, w2 = 0, w3 = 0, ap, d, u);
  forprime(p = 3, 20000,
    if(N % p == 0 || p == l, next);
    ap = ellap(E, p); d = Mod(ap^2 - 4*p, l);
    if(!w1 && d != 0 && !issquare(d), w1 = p);
    if(!w2 && d != 0 && issquare(d) && Mod(ap, l) != 0, w2 = p);
    u = Mod(ap^2, l) / Mod(p, l);
    if(!w3 && u != 0 && u != 1 && u != 2 && u != 4 && u^2 - 3*u + 1 != 0, w3 = p);
    if(w1 && w2 && w3, break));
  [w1, w2, w3];
}

/* Real period of the identity component by direct integration of
   dx / sqrt(4x^3 + b2 x^2 + 2 b4 x + b6) from the largest real root to infinity, doubled. */
omega0_direct(E) =
{
  my(f = 4*x^3 + E.b2*x^2 + 2*E.b4*x + E.b6, e1 = vecmax(polrootsreal(f)), P, Qp);
  /* x = e1 + t^2, dx = 2t dt; f(e1+t^2) = t^2 * Qp(t) with Qp(0) = f'(e1) > 0 */
  P = subst(f, x, e1 + t^2); Qp = sum(k = 2, poldegree(P, t), polcoef(P, k, t) * t^(k-2));
  2 * intnum(s = 0, [oo, -2], 2 / sqrt(subst(Qp, t, s)));
}

analyze(a, q) =
{
  my(E = ellinit(a), Em, gr, N, T, cinf, c, cl, rk, pts, G, Reg, L2, Om0, Om0d, Omf, sha, iso, ap, ord);
  Em = ellminimalmodel(E); E = Em;
  gr = ellglobalred(E); N = gr[1]; c = gr[3];
  T = elltors(E); cinf = if(E.disc > 0, 2, 1);
  print("==== curve ", E[1..5], "  conductor ", N, " = ", factor(N));
  print("disc ", E.disc, " = ", factor(E.disc), "   c_inf ", cinf, "   j ", E.j);
  print("prod c_l = ", c);
  for(i = 1, #gr[4][,1], my(p = gr[4][i,1], lr = elllocalred(E, p)); print("  p=", p, " kodaira=", lr[2], " c_p=", lr[4], " a_p=", ellap(E, p)));
  print("torsion ", T);
  iso = ellisomat(E); print("isogeny class size ", #iso[1], "  degrees ", iso[2][1,]);
  for(i = 1, #iso[1], my(F = ellinit(iso[1][i][1]), Fm = ellminimalmodel(F)); print("  class member ", i, ": ", Fm[1..5], "  omega1 ", Fm.omega[1], "  T ", elltors(Fm)[1], "  c ", ellglobalred(Fm)[3]));
  print("root number ", ellrootno(E), "   analytic rank ", ellanalyticrank(E));
  rk = ellrank(E); print("ellrank bounds [", rk[1], ",", rk[2], "]");
  pts = rk[4];
  my(S0 = ellsaturation(E, pts, 1000), G0 = ellheightmatrix(E, S0), L = qflllgram(G0), B = vector(2));
  for(j = 1, 2, my(Pt = [0]); for(i = 1, 2, Pt = elladd(E, Pt, ellmul(E, S0[i], L[i,j]))); B[j] = Pt);
  print("ellrank points ", pts, " -> saturated (primes<1000) ", S0, "  index of ellrank pts in saturation: ", sqrtint(round(matdet(ellheightmatrix(E, pts))/matdet(G0))));
  G = ellheightmatrix(E, B); Reg = matdet(G);
  print("basis P = ", B[1], "  Q = ", B[2]);
  print("height Gram ", G, "   Reg ", Reg);
  Om0 = E.omega[1]; Om0d = omega0_direct(E); Omf = cinf * Om0;
  print("Omega_0 (E.omega[1]) ", Om0, "   Omega_0 (direct integral) ", Om0d, "   diff ", Om0 - Om0d);
  print("Omega_full ", Omf);
  L2 = lfun(lfuncreate(E), 1, 2) / 2;
  print("L''(E,1)/2! ", L2, "   L(E,1) ", lfun(lfuncreate(E), 1), "   L'(E,1) ", lfun(lfuncreate(E), 1, 1));
  sha = L2 * T[1]^2 / (Omf * Reg * c);
  print("Sha_an ", sha);
  ap = ellap(E, q); ord = (ap % q != 0);
  print("q=", q, ": a_q ", ap, "  ordinary ", ord, "  anomalous ", (ap % q == 1), "  q|N ", (N % q == 0), "  q|c ", (c % q == 0), "  q|T ", (T[1] % q == 0));
  print("Serre witnesses (irreducible, non-normalizer-nonsplit, non-exceptional) at q=", q, ": ", serre_full(E, q, N));
  print("predicted h/w^2 = -c_inf*Sha_an*c/T^2 mod q = ", Mod(-cinf * round(sha) * c, q) / Mod(T[1]^2, q));
  print("generators on minimal model: ", ellisoncurve(E, B[1]), ellisoncurve(E, B[2]));
}

analyze([0,1,1,-2,0], 7);
analyze([0,-1,1,-9,9], 7);
analyze([0,1,0,-10,9], 7);
analyze([0,1,1,-8,-6], 7);
analyze([0,1,0,-12,4], 7);
analyze([0,0,0,-7,36], 7);
analyze([0,1,0,12,-14], 7);
analyze([0,-1,0,-49,-86], 7);
analyze([0,-1,0,-53,102], 7);
analyze([0,0,0,2,-33], 7);
quit;
