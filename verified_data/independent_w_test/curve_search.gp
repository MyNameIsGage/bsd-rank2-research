\\ Search small-coefficient curves: prime conductor N < 30000, disc < 0, root number +1,
\\ Tamagawa product >= 2, analytic rank 2.  Prints minimal models.
seen = Map();
{
forvec(v = [[0,1],[-1,1],[0,1],[-60,60],[-60,60]],
  my(E, N, gr, ar);
  E = ellinit(v);
  if(#E == 0, next);
  if(E.disc >= 0, next);
  gr = ellglobalred(E); N = gr[1];
  if(N > 30000 || !isprime(N), next);
  E = ellinit(ellchangecurve(E, gr[2])[1..5]);
  if(mapisdefined(seen, E[1..5]), next); mapput(seen, E[1..5], 1);
  if(gr[3] < 2, next);
  if(ellrootno(E) != 1, next);
  ar = ellanalyticrank(E);
  if(ar[1] == 2, print([N, E[1..5], gr[3], E.disc, elltors(E)[1]])));
}
