/* Bounded search (Claude, 2026-12-01): first curves (small coefficients, conductor <= 5000, good ordinary at 5,
   trivial torsion, v_5(Tamagawa) = 1, analytic Sha = 1, mod-5 irreducible) of analytic rank 0 and of rank 1. */
default(realprecision, 38);
irr(E) = { my(N = ellglobalred(E)[1]); forprime (l = 2, 2000, if (N % l == 0 || l == 5, next); my(d = Mod(ellap(E, l)^2 - 4*l, 5)); if (d != 0 && !issquare(d), return(l))); 0 };
need = [1, 1]; t0 = getabstime();
{
for (a1 = 0, 1, for (a2 = -1, 1, for (a3 = 0, 1, for (a4 = -80, 80, for (a6 = -80, 80,
  if (need == [0, 0] || getabstime() - t0 > 80000, break(5));
  my(E = ellinit([a1,a2,a3,a4,a6]), G, Em, r);
  if (#E == 0, next);
  G = ellglobalred(E); if (G[1] > 5000 || G[1] % 5 == 0 || ellap(E, 5) % 5 == 0 || valuation(G[3], 5) != 1, next);
  Em = ellminimalmodel(E); if (elltors(Em)[1] != 1 || !irr(Em), next);
  r = ellanalyticrank(Em)[1]; if (r > 1 || !need[r + 1], next);
  need[r + 1] = 0;
  print("RANK", r, " ", Em[1..5], " N=", G[1], " Tam=", G[3], " local=", apply(p -> [p, elllocalred(Em, p)[4]], factor(G[1])[,1]~),
        " a_5=", ellap(Em, 5), " irr witness l=", irr(Em)))))));
}
print("done in ", (getabstime() - t0) / 1000., " s");
quit
