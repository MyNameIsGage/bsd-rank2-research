\\ Search: squarefree conductor N < NMAX, disc < 0, root number +1, Tamagawa product >= 3,
\\ trivial torsion, analytic rank 2.  B and NMAX set before reading.
seen = Map();
{
forvec(v = [[0,1],[-1,1],[0,1],[-B,B],[-B,B]],
  my(E, N, gr, ar, D);
  E = ellinit(v); if(#E == 0, next);
  D = E.disc; if(D >= 0, next);
  if(abs(D) > 10^12, next);
  gr = ellglobalred(E); N = gr[1];
  if(N > NMAX || !issquarefree(N) || gr[3] < 3, next);
  E = ellinit(ellchangecurve(E, gr[2])[1..5]);
  if(mapisdefined(seen, E[1..5]), next); mapput(seen, E[1..5], 1);
  if(elltors(E)[1] != 1, next);
  if(ellrootno(E) != 1, next);
  ar = ellanalyticrank(E);
  if(ar[1] == 2, print([N, factor(N)[,1]~, E[1..5], gr[3], E.disc, [gr[5][i][4] | i<-[1..#gr[5]]]])));
}
