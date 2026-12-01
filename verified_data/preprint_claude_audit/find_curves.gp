/* Bounded model searches for the discovery probes (Claude, 2026-12-01). Each search stops at its first hit.
   (1) a curve of conductor 1141 with analytic rank 2 and Tamagawa product 5 (census row 1141a1);
   (2) a rank-0 curve, conductor <= 3000, with analytic Sha = 25 (Sha[5] = (Z/5)^2 expected). */
default(realprecision, 38);
found = 0;
{
for (a1 = 0, 1, for (a2 = -1, 1, for (a3 = 0, 1, for (a4 = -60, 60, for (a6 = -60, 60,
  if (found, break(5));
  my(E, N);
  E = ellinit([a1,a2,a3,a4,a6]); if (#E == 0, next);
  N = ellglobalred(E)[1];
  if (N == 1141 && ellglobalred(E)[3] == 5 && ellanalyticrank(E)[1] == 2,
     my(Em = ellminimalmodel(E)); print("H1MODEL ", Em[1..5], " N=", N, " tam=", ellglobalred(Em)[3], " tors=", elltors(Em)[1]); found = 1))))));
}
found = 0; t0 = getabstime();
{
for (a1 = 0, 1, for (a2 = -1, 1, for (a3 = 0, 1, for (a4 = -40, 40, for (a6 = -40, 40,
  if (found || getabstime() - t0 > 80000, break(5));
  my(E, G, N, L, S);
  E = ellinit([a1,a2,a3,a4,a6]); if (#E == 0, next);
  G = ellglobalred(E); N = G[1];
  if (N > 3000, next);
  E = ellminimalmodel(E); G = ellglobalred(E);
  L = lfun(E, 1);
  if (abs(L) < 1e-20, next);
  S = L * elltors(E)[1]^2 / (E.omega[1] * if(E.disc > 0, 2, 1) * G[3]);
  if (S > 1e-6 && abs(S - 25) < 1e-6,
     print("H2MODEL ", E[1..5], " N=", N, " Sha_an=", S, " tam=", G[3], " tors=", elltors(E)[1], " disc=", E.disc); found = 1))))));
}
print("done");
quit
