/* Fresh split-prime pipeline (Claude, 2026-11-30).  Written from the definitions in
   PREDICTION.txt; no code from elsewhere in verified_data/ was opened or imported.

   eligible(E, q, rmin, rmax)   eligible auxiliary primes
   leastprimroot(r)             least primitive root mod r (own search, not znprimroot)
   w_division(E, r, q, P, Q, g) method A: q-division points over F_{r^q}, Kummer translations
                                u_R = Frob(R') - R', PARI ellweilpairing, log base zeta
   w2_tate(E, r, q, P, Q, g)    method B: no division points; reduced Tate pairings of P, Q
                                against a basis T1, T2 of E[q](F_r) give the coordinates of
                                u_P, u_Q up to one global sign, hence w^2
   hbins(M, xp, r, q, g)        exact rational bins S_j = sum_{j(a)=j} M+(a/r) via mseval
   calib(E, M, xp, n)           compare mseval on {oo -> a/c}, N | c, with numerically
                                integrated closed-path periods Re(F(gamma tau) - F(tau))/Omega_0 */

leastprimroot(r) =
{
  my(f = factor(r - 1)[, 1]);
  for(g = 2, r - 1,
    my(ok = 1);
    for(i = 1, #f, if(Mod(g, r)^((r - 1) / f[i]) == 1, ok = 0; break));
    if(ok, return(g)));
}

eligible(E, q, rmin, rmax) =
{
  my(L = List(), q2 = q^2, N = ellglobalred(E)[1], start);
  start = rmin + lift(Mod(1 - rmin, q2));
  forstep(r = start, rmax, q2,
    if(!isprime(r) || N % r == 0 || r == q, next);
    my(ap = ellap(E, r));
    if((r + 1 - ap) % q2 != 0 || (ap - 2) % q != 0, next);
    my(cyc = ellgroup(E, r));
    if(#cyc == 2 && cyc[2] % q == 0, listput(L, r)));
  Vec(L);
}

dlog_zeta(e, zeta, q) =
{
  my(r = zeta.mod, ee);
  if(type(e) == "t_FFELT",
    if(poldegree(e.pol) > 0, error("dlog_zeta: value not in F_r"));
    ee = Mod(lift(polcoef(e.pol, 0)), r),
    ee = Mod(lift(e), r));
  for(k = 0, q - 1, if(zeta^k == ee, return(k)));
  error("dlog_zeta: not a q-th root of unity");
}

/* one Kummer translation u_R in E(F_{r^q}) */
kummer_translation(E, EK, K, r, q, R, xn) =
{
  my(f, fa, xx = 0, ys, RK, Rp, found = 0, Fr, u);
  f = (xn[1] - R[1] * xn[2]) * K^0;
  fa = factor(f)[, 1];
  for(i = 1, #fa, if(poldegree(fa[i]) == 1, xx = -polcoef(fa[i], 0) / polcoef(fa[i], 1); found = 1; break));
  if(!found, error("no x-root of the division equation in F_{r^q}"));
  RK = [R[1] * K^0, R[2] * K^0];
  ys = ellordinate(EK, xx);
  found = 0;
  for(i = 1, #ys, Rp = [xx, ys[i]]; if(ellmul(EK, Rp, q) == RK, found = 1; break));
  if(!found, error("no y with q R' = R"));
  Fr = [Rp[1]^r, Rp[2]^r];
  u = ellsub(EK, Fr, Rp);
  if(ellmul(EK, u, q) != [0], error("u_R not q-torsion"));
  if(u != [0] && (u[1]^r != u[1] || u[2]^r != u[2]), error("u_R not F_r-rational"));
  u;
}

w_division(E, r, q, P, Q, g) =
{
  my(K = ffgen([r, q], 't), EK = ellinit(E[1..5], K), xn = ellxn(E, q), uP, uQ, e, zeta, ec);
  zeta = Mod(g, r)^((r - 1) / q);
  uP = kummer_translation(E, EK, K, r, q, P, xn);
  uQ = kummer_translation(E, EK, K, r, q, Q, xn);
  if(uP == [0] || uQ == [0], return(0));
  e = ellweilpairing(EK, uP, uQ, q);
  ec = e.pol;
  if(poldegree(ec) > 0, error("pairing value not in F_r"));
  dlog_zeta(Mod(polcoef(ec, 0), r), zeta, q);
}

w2_tate(E, r, q, P, Q, g) =
{
  my(Er = ellinit(E[1..5], r), G, cyc, T1, T2, zeta, ex = (r - 1) / q, eps, Pr, Qr, e1P, e2P, e1Q, e2Q, wB);
  zeta = Mod(g, r)^ex;
  G = ellgroup(Er, , 1); cyc = G[2];
  if(#cyc != 2 || cyc[2] % q, error("E[q] not rational"));
  /* basis of E[q](F_r) from random points pushed into the q-primary part (PARI's generators
     need not have orders cyc[1], cyc[2] individually, so they are not used) */
  setrand(1);
  my(n = G[1], m = n / q^valuation(n, q), S, w12);
  T1 = [0]; T2 = [0]; eps = 0;
  while(eps == 0,
    S = ellmul(Er, random(Er), m);
    while(S != [0] && ellmul(Er, S, q) != [0], S = ellmul(Er, S, q));
    if(S == [0], next);
    if(T1 == [0], T1 = S; next);
    w12 = ellweilpairing(Er, T1, S, q);
    eps = dlog_zeta(w12, zeta, q);
    if(eps != 0, T2 = S));
  Pr = [Mod(P[1], r), Mod(P[2], r)]; Qr = [Mod(Q[1], r), Mod(Q[2], r)];
  my(tp = (T, R) -> dlog_zeta(elltatepairing(Er, T, R, q)^ex, zeta, q));
  e1P = tp(T1, Pr); e2P = tp(T2, Pr); e1Q = tp(T1, Qr); e2Q = tp(T2, Qr);
  wB = lift(Mod(e1P * e2Q - e2P * e1Q, q) / eps);
  [lift(Mod(wB, q)^2), [e1P, e2P, e1Q, e2Q, eps], cyc];
}

hbins(M, xp, r, q, g) =
{
  my(S = vector(q), a = 1, j);
  for(k = 0, r - 2,
    j = (q - k % q) % q;
    S[j + 1] += mseval(M, xp, [oo, a / r]);
    a = (a * g) % r);
  S;
}

Hfrombins(S, q) = sum(j = 0, q - 1, binomial(j, 2) * S[j + 1]);

Fser(an, tau) = { my(qq = exp(2*Pi*I*tau), s = 0., qn = 1.); for(n = 1, #an, qn *= qq; s += an[n] / n * qn); s; }

calib(E, M, xp, n) =
{
  my(N = ellglobalred(E)[1], c = N, an = ellan(E, ceil(9.5 * N)), om0 = E.omega[1], cnt = 0, d = 0, out = List());
  while(cnt < n,
    d++; if(gcd(d, c) != 1, next);
    my(aa = lift(Mod(d, c)^-1), bb = (aa * d - 1) / c, tau = (-d + I) / c, gt, num, ms);
    gt = (aa * tau + bb) / (c * tau + d);
    num = real(Fser(an, gt) - Fser(an, tau)) / om0;
    ms = mseval(M, xp, [oo, aa / c]);
    listput(out, [aa, c, ms, num, abs(ms - num)]); cnt++);
  Vec(out);
}
