\\ Independent cross-audit of codex-track be8d724 (experiments/anomalous_kappa_anomaly).
\\ Written from scratch by [CLAUDE]; does not read or call any Astra script or CSV.
\\ Generators: ellrank + ellsaturation (NOT Cremona allgens).
\\ Heights: (i) own Mazur-Tate-type height with the classical sigma (e = 0) built from
\\ the Weierstrass recursion in the formal-log variable z; (ii) PARI ellpadicheight,
\\ used only for the canonical-e regulator and a normalization cross-check.
\\ Usage: gp -q -s 1G audit.gp   (reads PREC from the environment default below)

PREC = if(type(PREC)=="t_INT", PREC, 24);   \\ p-adic digits for own heights
NPARI = if(type(NPARI)=="t_INT", NPARI, 14); \\ digits for ellpadicheight

\\ --- classical Weierstrass P coefficients: P(z) = z^-2 + sum_{n>=2} c_n z^(2n-2)
wpcoef(E, K) = {
  my(g2 = E.c4/12, g3 = E.c6/216, c = vector(K));
  c[2] = g2/20; c[3] = g3/28;
  for(n = 4, K, c[n] = 3/((2*n+1)*(n-3)) * sum(m = 2, n-2, c[m]*c[n-m]));
  c;
}

\\ log sigma_0(z) = log z - sum c_n z^(2n)/((2n-1)(2n))     (Iwasawa log)
logsig0(z, c) = log(z) - sum(n = 2, #c, c[n]*z^(2*n)/((2*n-1)*(2*n)));

\\ own height H_0(W) = (2/L) log(d_W / sigma_0(t_W)), W in Gamma_1
hgt0(E, W, p, c, lser, L) = {
  my(x = W[1], y = W[2], d = sqrtint(denominator(x)), t, z);
  if(d^2 != denominator(x), error("denominator not a square"));
  t = -x/y + O(p^(PREC+4));
  if(valuation(t, p) < 1, error("point not in E_1"));
  z = subst(lser, 'T, t);
  [2/L*(log(d + O(p^(PREC+4))) - logsig0(z, c)), z];
}

redpt(P, p) = if(P == [0] || valuation(P[1], p) < 0, [0], [P[1]*Mod(1,p), P[2]*Mod(1,p)]);

\\ discrete log of Q in <g> inside E(F_p) (g of order p)
dlogp(Ep, g, Q, p) = { for(k = 0, p-1, if(ellmul(Ep, g, k) == Q, return(k))); error("dlog"); }

\\ sum of Miller slopes for T of order p on reduced curve, k = 1..p-2 (k=1 tangent)
slopesum(Ep, T, p) = {
  my(a1 = Ep.a1, a2 = Ep.a2, a3 = Ep.a3, a4 = Ep.a4, s = 0, kT, sl);
  for(k = 1, p-2,
    kT = ellmul(Ep, T, k);
    if(k == 1, sl = (3*T[1]^2 + 2*a2*T[1] + a4 - a1*T[2]) / (2*T[2] + a1*T[1] + a3),
               sl = (kT[2] - T[2]) / (kT[1] - T[1]));
    s += sl);
  s;
}

\\ E(Q_p)[p] != 0 ?  via p-adic roots of the p-division polynomial, then y in Q_p
localsplit(E, p) = {
  my(rts = polrootspadic(elldivpol(E, p), p, 8), x, D);
  for(i = 1, #rts, x = rts[i];
    D = (E.a1*x + E.a3)^2 + 4*(x^3 + E.a2*x^2 + E.a4*x + E.a6);
    if(issquare(D), return(1)));
  0;
}

vp(x, p) = if(x == 0, "inf", valuation(x, p));
unitmod(x, p, k) = if(x == 0, 0, lift(Mod(truncate(x / p^valuation(x,p)), p^k)));
modpk(x, p, k) = if(valuation(x,p) >= k, 0, if(valuation(x,p) < 0, Str("v=",valuation(x,p)), lift(Mod(truncate(x), p^k))));

audit(lab, ai, p) = {
  my(E = ellinit(ai), gr = ellglobalred(E), tam = gr[3], m, rk, P, r, Ep, ordp, piv,
     ph, kk, S, D, N, Q, c, lser, L, Hq, zq, G0, z, kap, R0, F, Hm, Gc, Rc, Rpari,
     A, w, d, M, U, T, cc, col, mu, split, c6 = E.c6, vk, vR, out);
  if(E.disc != ellminimalmodel(E).disc, error("not minimal"));
  m = p + 1 - ellap(E, p);
  rk = ellrank(E);
  if(rk[1] != rk[2], error(Str(lab, ": rank not proven ", rk[1..2])));
  P = ellsaturation(E, rk[4], max(p, 13));
  r = #P;
  if(r != rk[1], error("rank/points mismatch"));
  if(tam % p == 0, error("p | Tam"));
  if(m % p, error("not anomalous"));
  Ep = ellinit(ai, p);
  ph = vector(r, i, ellmul(Ep, redpt(P[i], p), m/p));
  piv = 0; for(i = 1, r, if(ph[i] != [0], piv = i; break));
  if(!piv, return(Str(lab, " iota=0")));
  \\ adapted unimodular S: f = P*S, f_1 = P_piv, f_j = P_j - k_j P_piv
  S = matid(r);
  if(piv != 1, S[,1] = matid(r)[,piv]; S[,piv] = matid(r)[,1]);
  for(j = 2, r, my(jj = if(j == piv, 1, j));
    kk = dlogp(Ep, ph[piv], ph[jj], p); S[piv, j] -= kk);
  if(abs(matdet(S)) != 1, error("S not unimodular"));
  \\ own heights on Q_i = N P_i in Gamma_1
  N = lcm(m, tam);
  Q = vector(r, i, ellmul(E, P[i], N));
  c = wpcoef(E, 2*PREC + 10);
  lser = Pol(truncate(ellformallog(E, 2*PREC + 10, 'T)), 'T);
  L = log(1 + p + O(p^(PREC+4)));
  Hq = matrix(r, r); zq = vector(r);
  for(i = 1, r, my(h = hgt0(E, Q[i], p, c, lser, L)); Hq[i,i] = h[1]; zq[i] = h[2]);
  for(i = 1, r, for(j = i+1, r,
    Hq[i,j] = Hq[j,i] = (hgt0(E, elladd(E, Q[i], Q[j]), p, c, lser, L)[1] - Hq[i,i] - Hq[j,j])/2));
  G0 = Hq / N^2; z = zq~ / N;
  kap = z~ * matadjoint(G0) * z;
  R0 = matdet(G0);
  \\ PARI canonical heights for the regulator + normalization check
  F = matrix(r, r); Hm = matrix(r, r);
  for(i = 1, r, for(j = i, r, my(h = ellpadicheight(E, p, NPARI, P[i], P[j]));
    F[i,j] = F[j,i] = h[1]; Hm[i,j] = Hm[j,i] = h[2]));
  my(s2 = ellpadics2(E, p, NPARI), LL = log(1 + p + O(p^(NPARI+2))));
  Gc = (F - s2*Hm) / LL;
  Rc = matdet(Gc);
  Rpari = ellpadicregulator(E, p, NPARI, P) / LL^r;
  \\ check Hm = -z z^T and G0 - Gc proportional to z z^T
  my(zz = z*z~, hmok = valuation(Hm + zz, p) >= NPARI - 6, diff = G0 - Gc, ratio = diff[1,1]/zz[1,1], propok);
  propok = (valuation(diff - ratio*zz, p) >= NPARI - 8);
  \\ adapted quantities
  D = matdiagonal(concat([p], vector(r-1, i, 1)));
  A = D * S~ * Gc * S * D;
  w = D * S~ * z / p;
  d = matdet(A);
  M = lcm(m/p, tam);
  my(f1 = [0]); for(i = 1, r, f1 = elladd(E, f1, ellmul(E, P[i], S[i,1])));
  U = ellmul(Ep, redpt(f1, p), M);
  T = ellneg(Ep, U);
  cc = -(slopesum(Ep, T, p) - Ep.a1) / M;
  col = vector(r, i, Mod(truncate(A[i,1]), p) - cc * Mod(truncate(w[i]), p));
  split = localsplit(E, p);
  vk = valuation(kap, p); vR = valuation(Rc, p);
  out = [lab, gr[1], p, m, r, tam, vR, vk, vp(c6, p), split,
         \\ kappa from own heights (e=0) vs kappa from PARI matrices (e-independent)
         valuation(kap - Gc_kappa(Gc, z), p),
         hmok, propok, valuation(Rc - Rpari, p) - vR,
         lift(cc), col == vector(r, i, Mod(0,p)),
         unitmod(kap, p, 3), unitmod(Rc, p, 3),
         \\ kappa/d residue mod 25 and 2 c6/5 mod 25 (order-ten test)
         if(m == 10, modpk(kap/d, p, 2), "-"), if(m == 10, lift(Mod(2*c6/5, 25)), "-"),
         lift(Mod(truncate(e_star(G0, Gc, z, L)), p^3))];
  out;
}

Gc_kappa(G, z) = z~ * matadjoint(G) * z;
\\ canonical e with G_e = G_0 - e/(12L) z z^T  =>  e* = -12 L (Gc - G0)[1,1]/z1^2
e_star(G0, Gc, z, L) = -12 * L * (Gc[1,1] - G0[1,1]) / z[1]^2;
