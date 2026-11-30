\\ Wider search: disc < 0 and -disc = p^k with p prime, k >= 2 (so a prime-conductor
\\ curve can have Tamagawa number c_p = k >= 2).  Then root number +1 and analytic rank 2.
\\ Usage: gp -q curve_search2.gp with B set before reading.
{
forvec(v = [[0,1],[-1,1],[0,1],[-B,B],[-B,B]],
  my(a1=v[1],a2=v[2],a3=v[3],a4=v[4],a6=v[5],b2,b4,b6,b8,D,p,k,E,gr,ar);
  b2 = a1^2+4*a2; b4 = 2*a4+a1*a3; b6 = a3^2+4*a6;
  b8 = a1^2*a6+4*a2*a6-a1*a3*a4+a2*a3^2-a4^2;
  D = -b2^2*b8 - 8*b4^3 - 27*b6^2 + 9*b2*b4*b6;
  if(D >= 0, next);
  k = ispower(-D, , &p); if(k < 2 || !isprime(p), next);
  E = ellinit(v); gr = ellglobalred(E);
  if(!isprime(gr[1]) || gr[3] < 2, next);
  E = ellinit(ellchangecurve(E, gr[2])[1..5]);
  if(ellrootno(E) != 1, next);
  ar = ellanalyticrank(E);
  if(ar[1] == 2, print([gr[1], E[1..5], gr[3], E.disc, elltors(E)[1], ellglobalred(E)[5]])));
}
