\\ RC-5: rank-3 p-adic regulator kernel for a general minimal Weierstrass model (generalizes rank3_5077a1/kernel.gp).
\\
\\ Changes from the 5077a1 kernel:
\\  * Points in E^0 everywhere: the basis P_i is replaced by U_i = c P_i, c = lcm of the component-group exponents
\\    (here c = 1 or 2). Then R(U) = c^(2r) R(P), a unit multiple for q > c.
\\  * Rational points: for U = (a/delta^2, b/delta^3) in E^0 at every prime, the denominator of nU is
\\    d(nU) = |delta^(n^2) psi_n(U)| (EDS of a point of everywhere-nonsingular reduction). Everything is computed mod q^K,
\\    which needs q not | delta and q not | psi_2(U) (else: PARI fallback).
\\  * sigma: log(sigma/t') = c1(e) u + c2(e) u^2 + O(u^3), u = t'^2, t' = -x/(y + (a1 x + a3)/2), with c1, c2 polynomials
\\    in e computed per curve from the Mazur-Tate ODE (same series code as rank3_5077a1/sigma_tprime.gp).
\\  * e = E_2 mod q from the Cartier coefficient, e == b2 + 12 B/A (RC-1), as in the 5077a1 kernel.
\\ Height: H(U) = (2/(n^2 L)) [ (1/2) log(F/A^2) - c1(e) u - c2(e) u^2 ],  n = #E(F_q),  L = log_q(1+q),
\\ with d = d(nU), A = d^2 x(nU), F = d^6 f(x(nU)), f = x^3 + b2/4 x^2 + b4/2 x + b6/4.  Polarization over
\\ U1, U2, U3, U1+U2, U2+U3, U1-U3.  Precision as in RC-3: R exact mod q^2 for q not | n, mod Z_q for q | n.

{psi_init(E, U) = my(x = U[1], y = U[2], w2, w3, w4, w5);
  w2 = 2*y + E.a1*x + E.a3;
  w3 = 3*x^4 + E.b2*x^3 + 3*E.b4*x^2 + 3*E.b6*x + E.b8;
  w4 = w2*(2*x^6 + E.b2*x^5 + 5*E.b4*x^4 + 10*E.b6*x^3 + 10*E.b8*x^2 + (E.b2*E.b8 - E.b4*E.b6)*x + (E.b4*E.b8 - E.b6^2));
  w5 = w4*w2^3 - w3^3;
  [1, w2, w3, w4, w5];}

\\ EDS double-and-add mod M (identical to rank3_5077a1/kernel.gp); inputs may be rationals with M-unit denominators.
{eds(Wi, n, M) = my(W = vector(5, i, Mod(Wi[i], M)), i2 = 1/W[2], w, b = binary(n));
  w = [-W[2], -W[1], Mod(0,M), W[1], W[2], W[3], W[4], W[5]];
  for(s = 2, #b,
    my(g = (j) -> w[j+4], nw = vector(9));
    for(i = 1, 9,
      my(r = i - 4, h);
      if(r % 2 == 0, h = r/2;
          nw[i] = (g(h+2)*g(h)*g(h-1)^2 - g(h)*g(h-2)*g(h+1)^2) * i2,
        h = (r-1)/2;
          nw[i] = g(h+2)*g(h)^3 - g(h-1)*g(h+1)^3));
    w = if(b[s] == 0, nw[1..8], nw[2..9]));
  [w[3], w[4], w[5]];}

{cartier_e(E, q) = my(j = (q-1)/2, f = Mod(1,q)*('x^3 + E.b2/4*'x^2 + E.b4/2*'x + E.b6/4), g = lift(f^j), Aq, Bq);
  Aq = Mod(polcoef(g, q-1), q); Bq = Mod(polcoef(g, q-2), q);
  [lift(E.b2 + 12*Bq/Aq), lift(Aq)];}

\\ sigma coefficients: returns [c1(e), c2(e), odd-check] as polynomials in 'e
{sigser(E, e2, N) = my(t='t, z=ellformallog(E,N,t), om=deriv(z,t), g, G1, G2);
  g = ellformalpoint(E,N,t)[1] - 1/z^2 + (E.b2 - e2)/12; G1 = intformal(g*om,t); G2 = intformal(G1*om,t); z*exp(-G2);}
{sigcoef(E) = my(N = 9, sg = sigser(E, 'e, N), P = ellformalpoint(E, N, 't), tp, tinv, ls);
  tp = -P[1]/(P[2] + (E.a1*P[1] + E.a3)/2); tinv = serreverse(tp);
  ls = log(subst(sg/'t, 't, tinv) / 't * tinv);
  [truncate(polcoef(ls, 2, 't)), truncate(polcoef(ls, 4, 't)), vector(3, k, truncate(polcoef(ls, 2*k-1, 't)))];}

\\ curve record: [E, P basis, c, U (6 polarization points in E^0 everywhere), c1(e), c2(e), delta-lcm]
{kinit(ainv, P) = my(E = ellinit(ainv), gr = ellglobalred(E), c = 1, U, sc);
  for(i = 1, #gr[4][,1], c = lcm(c, elllocalred(E, gr[4][i,1])[4]));   \\ c_p (component group exponent divides c_p)
  U = vector(3, i, ellmul(E, P[i], c));
  U = concat(U, [elladd(E, U[1], U[2]), elladd(E, U[2], U[3]), ellsub(E, U[1], U[3])]);
  sc = sigcoef(E);
  if(sc[3] != [0,0,0], error("sigma series not even for ", ainv));
  [E, P, c, U, sc[1], sc[2], lcm(vector(6, i, denominator(U[i][1])))];}

\\ [log(F/A^2)/2, u] for nU mod q^K, or 0 if q | delta or q | psi_2(U)
{ptlog(E, q, U, n, K) = my(Wi, V, M = q^K, x, dl, d, A, F);
  dl = denominator(U[1]); if(dl % q == 0, return(0));
  dl = sqrtint(dl);                                   \\ x = a/delta^2
  Wi = psi_init(E, U); if(valuation(Wi[2], q) > 0, return(0));
  V = eds(Wi, n, M);
  x = Mod(U[1], M);
  d = Mod(dl, M)^(n^2) * V[2];
  A = Mod(dl, M)^(2*n^2) * (x*V[2]^2 - V[1]*V[3]);
  F = A^3 + E.b2/4*A^2*d^2 + E.b4/2*A*d^4 + E.b6/4*d^6;
  [log(lift(F)/lift(A)^2 + O(q^K))/2, lift(A)^2*lift(d)^2/lift(F) + O(q^K)];}

\\ [R(U basis), R(P basis) = R(U)/c^6, Gram(U)] or 0
{kreg(K0, q, e, K) = my(E = K0[1], n = q + 1 - ellap(E, q), L = log(1 + q + O(q^K)), H = vector(6), D, c1 = subst(K0[5], 'e, e), c2 = subst(K0[6], 'e, e), G = matrix(3,3));
  for(i = 1, 6, D = ptlog(E, q, K0[4][i], n, K); if(D == 0, return(0));
    H[i] = 2*(D[1] - (c1*D[2] + c2*D[2]^2)) / (n^2 * L));
  G[1,1] = H[1]; G[2,2] = H[2]; G[3,3] = H[3];
  G[1,2] = G[2,1] = (H[4] - H[1] - H[2])/2;
  G[2,3] = G[3,2] = (H[5] - H[2] - H[3])/2;
  G[1,3] = G[3,1] = (H[1] + H[3] - H[6])/2;
  my(R = matdet(G)); [R, R / K0[3]^6, G];}
