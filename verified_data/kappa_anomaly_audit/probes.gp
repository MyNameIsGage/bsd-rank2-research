\\ Probe A (hypothesis): the canonical e* implied by PARI's s2-normalised heights
\\ (relative to the classical sigma, e = 0) satisfies e* = b2 - 12*s2 (Katz E2 relation).
read("audit.gp");
probeA(lab, ai, p) = {
  my(E = ellinit(ai), rk = ellrank(E), P = ellsaturation(E, rk[4], 13), r = #P, m = p+1-ellap(E,p),
     N = lcm(m, ellglobalred(E)[3]), Q, c, lser, L, Hq, zq, G0, F, Hm, s2, LL, Gc, z, es);
  Q = vector(r, i, ellmul(E, P[i], N)); c = wpcoef(E, 2*PREC+10);
  lser = Pol(truncate(ellformallog(E, 2*PREC+10, 'T)), 'T); L = log(1+p+O(p^(PREC+4)));
  my(h = hgt0(E, Q[1], p, c, lser, L)); z = h[2]/N; G0 = h[1]/N^2;
  my(hp = ellpadicheight(E, p, NPARI, P[1])); s2 = ellpadics2(E, p, NPARI); LL = log(1+p+O(p^(NPARI+2)));
  Gc = (hp[1] - s2*hp[2])/LL;
  es = -12*L*(Gc - G0)/z^2;
  [lab, p, valuation(es - (E.b2 - 12*s2), p), valuation(es - 12*s2, p), valuation(es + 12*s2, p)];
}
print("Probe A [label,p, v(e*-(b2-12s2)), v(e*-12s2), v(e*+12s2)]:");
foreach([["433a1",[1,0,0,0,1],5],["446d1",[1,-1,0,-4,4],5],["5077a1",[0,0,1,-7,6],7],["4255a1",[0,0,1,-58,24],7],["4858b1",[1,0,1,-120,182],11],["389a1",[0,1,1,-2,0],13]], v, print(probeA(v[1],v[2],v[3])));

\\ Probe B (hypothesis): beta(T) = sum_{k=1}^{p-2} s_k(T) - a1 is F_p-linear on the order-p
\\ subgroup of E(F_p) (needed for c to be independent of the choice of M).
{
  my(tot = 0, bad = 0, curves = 0);
  foreach([5,7,11,13], p,
    for(a1=0,1, for(a2=0,p-1, for(a3=0,1, for(a4=0,p-1, for(a6=0,p-1,
      my(ai=[a1,a2,a3,a4,a6], Ep);
      if(ellinit(ai*Mod(1,p)) == [], next);
      Ep = ellinit(ai, p); my(n = ellcard(Ep)); if(n % p, next);
      curves++;
      my(g = ellmul(Ep, ellgenerators(Ep)[1], 0), T0);
      \\ find a point of order p
      my(G = ellgenerators(Ep), T = [0]);
      for(i = 1, #G, my(o = ellorder(Ep, G[i])); if(o % p == 0, T = ellmul(Ep, G[i], o/p); break));
      if(T == [0], error("no p-torsion"));
      my(b1 = slopesum(Ep, T, p) - Ep.a1);
      for(k = 2, p-1, tot++; if(slopesum(Ep, ellmul(Ep,T,k), p) - Ep.a1 != k*b1, bad++));
      if(b1 == 0, print("beta(T)=0 at ", ai, " p=", p)) ))))));
  print("Probe B: curves with p|#E(F_p): ", curves, "  multiples tested: ", tot, "  linearity failures: ", bad);
}
