\\ Method A for w_r: actual q-division points over F_{r^k} (PARI/GP finite fields),
\\ Kummer translation u_R = Frob(R') - R', Weil pairing of u_P,u_Q, log base zeta.
\\ Written from scratch for the independent w-test; nothing from verified_data/ is read.
\\ Also: independent dependence test via ellgroup generators and a brute-force
\\ 2-D discrete log on the q-primary part (no pairing, no division points).
\\
\\ Entry point: wrow(ainv, Pl, q, r)  -> vector
\\   [r, g, d1, d2, w, dep_det, uP, uQ, [deg of field for P', Q'], dlog coords]
\\ where Pl = [P, Q] rational points, E[q] subset E(F_r) must hold (d2 % q == 0).

lpr(r) = { my(f = factor(r-1)[,1], g = 2);
  while(1, my(ok = 1); for(i=1,#f, if(Mod(g,r)^((r-1)/f[i]) == 1, ok = 0; break)); if(ok, return(g)); g++); }

\\ x-coordinate numerator of [q]R' - x_R over Z[x]:  phi_q - xR*psi_q^2.
\\ ellxn gives [phi_q, psi_q^2] with x([q]P) = phi_q(x)/psi_q(x)^2 (degrees q^2, q^2-1).
divpolys(E, q) = ellxn(E, q);

\\ a point R' over a finite field with q*R' = R (R in E(F_r))
divpoint(ainv, R, q, r, DP) = { my(F = (DP[1] - R[1]*DP[2]) * Mod(1, r), fa, pol, t, x0, Ef, y0, Rp, B, C, D, m);
  fa = factormod(lift(F), r)[,1];
  \\ prefer a linear factor; otherwise one of minimal degree (degree must divide q)
  pol = fa[1]; for(i=1,#fa, if(poldegree(fa[i]) < poldegree(pol), pol = fa[i]));
  if(q % poldegree(pol), error("unexpected factor degree"));
  if(poldegree(pol) == 1, t = ffgen([r, 1], 't); x0 = lift(-polcoef(pol,0)/polcoef(pol,1)) * t^0,
     t = ffgen(subst(lift(pol), x, 't) * Mod(1, r), 't); x0 = t);
  Ef = ellinit(ainv, t);
  \\ y^2 + (a1 x + a3) y = x^3 + a2 x^2 + a4 x + a6
  B = ainv[1]*x0 + ainv[3]; C = x0^3 + ainv[2]*x0^2 + ainv[4]*x0 + ainv[5];
  D = B^2 + 4*C; if(!issquare(D), error("no y in field"));
  y0 = (-B + sqrt(D)) / 2; Rp = [x0, y0];
  if(!ellisoncurve(Ef, Rp), error("not on curve"));
  m = ellmul(Ef, Rp, q);
  if(m != [lift(R[1])*t^0, lift(R[2])*t^0], Rp = ellneg(Ef, Rp); m = ellmul(Ef, Rp, q);
     if(m != [lift(R[1])*t^0, lift(R[2])*t^0], error("division point failed")));
  [Ef, Rp, poldegree(pol)]; }

kummer_u(ainv, R, q, r, DP) = { my(V = divpoint(ainv, R, q, r, DP), Ef = V[1], Rp = V[2], Fr, u, ux, uy);
  Fr = [Rp[1]^r, Rp[2]^r];
  if(!ellisoncurve(Ef, Fr), error("frob"));
  u = elladd(Ef, Fr, ellneg(Ef, Rp));
  if(u == [0], return([[0], V[3]]));
  \\ coordinates must lie in F_r: constant polynomial representation
  ux = u[1].pol; uy = u[2].pol;
  if(poldegree(ux) > 0 || poldegree(uy) > 0, error("u not rational over F_r"));
  [[Mod(polcoef(ux,0), r), Mod(polcoef(uy,0), r)], V[3]]; }

\\ dependence of P,Q in E(F_r)/q via group generators, no pairings
depdet(Er, Pl, q, cyc, gens) = { my(n = cyc[1]*cyc[2], a = valuation(cyc[1], q), b = valuation(cyc[2], q),
  m = n / q^(a+b), G1 = ellmul(Er, gens[1], m), G2 = ellmul(Er, gens[2], m), co = vector(2));
  for(k = 1, 2, my(R7 = ellmul(Er, Pl[k], m), found = 0, A = [0], Bp);
    for(i = 0, q^a - 1,
      Bp = A;
      for(j = 0, q^b - 1, if(Bp == R7, co[k] = [i, j]; found = 1; break); Bp = elladd(Er, Bp, G2));
      if(found, break); A = elladd(Er, A, G1));
    if(!found, error("dlog failed")));
  [lift(Mod(co[1][1]*co[2][2] - co[1][2]*co[2][1], q)), co]; }

wrow(ainv, Pl, q, r) = { my(E = ellinit(ainv), DP = divpolys(E, q), Er = ellinit(ainv, r), g = lpr(r),
  zeta = Mod(g, r)^((r-1)/q), G = ellgroup(Er, , 1), cyc = G[2], gens = G[3], uP, uQ, e, w, dd, P0, Q0);
  if(#cyc < 2 || cyc[2] % q, error("not eligible"));
  P0 = [Mod(Pl[1][1], r), Mod(Pl[1][2], r)]; Q0 = [Mod(Pl[2][1], r), Mod(Pl[2][2], r)];
  uP = kummer_u(ainv, P0, q, r, DP); uQ = kummer_u(ainv, Q0, q, r, DP);
  if(uP[1] == [0] || uQ[1] == [0], e = Mod(1, r),
     if(ellmul(Er, uP[1], q) != [0] || ellmul(Er, uQ[1], q) != [0], error("u not q-torsion"));
     e = ellweilpairing(Er, uP[1], uQ[1], q));
  if(e^q != 1, error("pairing not q-th root"));
  w = -1; for(k = 0, q-1, if(zeta^k == e, w = k; break)); if(w < 0, error("log"));
  dd = depdet(Er, [P0, Q0], q, cyc, gens);
  [r, g, cyc[1], cyc[2], w, dd[1], if(uP[1]==[0],[0],lift(uP[1])), if(uQ[1]==[0],[0],lift(uQ[1])), [uP[2], uQ[2]], dd[2]]; }

\\ eligible primes in [lo, hi]: r prime, r = 1 mod q^2, r not dividing N, E[q] in E(F_r)
eligible(ainv, q, lo, hi) = { my(E = ellinit(ainv), N = ellglobalred(E)[1], out = List(), r0, ap, c);
  r0 = lo + lift(Mod(1 - lo, q^2));
  forstep(r = r0, hi, q^2, if(!isprime(r) || N % r == 0, next);
    ap = ellap(E, r); if((r + 1 - ap) % (q^2), next);
    c = ellgroup(ellinit(ainv, r)); if(#c == 2 && c[2] % q == 0, listput(out, r)));
  Vec(out); }
