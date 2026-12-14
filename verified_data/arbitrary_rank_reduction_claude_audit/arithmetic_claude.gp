\\ Claude's independent arithmetic checks for 234446a1 at p = 157 (and controls 5, 7, 11, 13).
\\ Run: gp -q -f -s 512M arithmetic_claude.gp
E = ellinit([1,-1,0,-79,289]);
P = [[6,-1],[4,3],[5,-2],[8,7]];
print("PARI ", version());
print("on curve: ", vector(4,i,ellisoncurve(E,P[i])));
G = ellglobalred(E); print("conductor ", G[1], "  Tamagawa ", G[4], "  local ", G[5]);
print("disc ", E.disc, " = ", factor(E.disc), "  torsion ", elltors(E)[1], "  rootno ", ellrootno(E));
print("isogeny class matrix ", ellisomat(E)[2]);
print("real height regulator ", matdet(ellheightmatrix(E, P)));

\\ ---- good ordinary, nonanomalous at 157 ----
p = 157; ap = ellap(E,p);
print("p=", p, " a_p=", ap, " #E(F_p)=", p+1-ap, "  a_p mod p=", ap%p);
print("v_117223(Delta)=", valuation(E.disc,117223), "  v_2(Delta)=", valuation(E.disc,2));

\\ ---- independence of P mod 157: own auxiliary primes q with v_157(#E(F_q)) = 1 ----
\\ Map Q -> [m/p] Q in E(F_q)[p] (cyclic of order p since v_p(m)=1); log against image of P[1]
\\ requires P[1] image nonzero; use discrete log in the cyclic group of order p.
rows = List(); qs = List();
{
forprime(q = 3000, 200000,
  if(G[1] % q == 0, next);
  m = q + 1 - ellap(E,q);
  if(valuation(m,p) != 1, next);
  Eq = ellinit(E, q);
  img = vector(4, i, ellmul(Eq, [Mod(P[i][1],q), Mod(P[i][2],q)], m/p));
  if(img[1] == [0], next);
  listput(rows, vector(4, i, if(img[i] == [0], 0, elllog(Eq, img[i], img[1], p))));
  listput(qs, q);
  if(#rows == 4, break));
}
R = matrix(4,4,i,j,rows[i][j]);
print("aux primes ", Vec(qs), "  rows ", R, "  det mod 157 = ", lift(Mod(matdet(R),p)));

\\ ---- p-adic regulator at 157 (controls and BSD product: padic_bsd_claude.gp) ----
{
  my(L = log(1 + p + O(p^12)));
  print("R_gamma(157), n=6 : ", ellpadicregulator(E, p, 6, P) / log(1 + p + O(p^6))^4);
  print("R_gamma(157), n=12: ", ellpadicregulator(E, p, 12, P) / L^4);
}
quit
