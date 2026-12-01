/* Brute-force search for fresh rank-2 curves (no elldata available).
   Family A: general small models, Delta>0 (c_inf=2), T=1, Tamagawa product c>1.
   Family B: models with a rational 2- or 3-torsion point.
   Output: candidates with analytic rank 2 and ellrank bounds [2,2]. */
default(parisizemax, 2*10^9);
seen = Map();
report(E, tag) =
{
  my(Em = ellminimalmodel(E), N, gr, c, T, cinf, ar, rk, key);
  key = Str(Em[1..5]);
  if(mapisdefined(seen, key), return(0)); mapput(seen, key, 1);
  gr = ellglobalred(Em); N = gr[1];
  if(N > 30000, return(0));
  if(ellrootno(Em) != 1, return(0));
  T = elltors(Em)[1]; cinf = if(Em.disc > 0, 2, 1); c = gr[3];
  if(tag == "A" && !(T == 1 && cinf == 2 && c > 1), return(0));
  if(tag == "B" && T == 1, return(0));
  ar = ellanalyticrank(Em)[1];
  if(ar != 2, return(0));
  rk = ellrank(Em);
  if(rk[1] != 2 || rk[2] != 2, return(0));
  print(tag, " N=", N, " a=", Em[1..5], " T=", T, " cinf=", cinf, " c=", c, " cl=", elltamagawa(Em), " disc=", Em.disc, " isog=", #ellisomat(Em)[1]);
  1;
}
cnt = 0;
{
for(a1 = 0, 1, for(a3 = 0, 1, for(a2 = -1, 1, for(a4 = -25, 25, for(a6 = -40, 40,
  my(v = [a1,a2,a3,a4,a6], E);
  E = ellinit(v);
  if(#E == 0, next);
  if(E.disc <= 0, next);
  cnt += report(E, "A"))))));
for(a = -12, 12, for(b = -50, 50,
  if(b == 0 || a^2 - 4*b == 0, next);
  my(E = ellinit([0,a,0,b,0])); cnt += report(E, "B")));
for(a1 = -6, 6, for(a3 = 1, 30,
  my(E = ellinit([a1,0,a3,0,0])); if(#E == 0, next); cnt += report(E, "B")));
print("total ", cnt);
}
quit;
