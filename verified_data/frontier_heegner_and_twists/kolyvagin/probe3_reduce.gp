\r heegner_lib.gp
\r kolyvagin_test.gp
default(realprecision, 620);
E = ellinit([0,1,1,-2,0]); N = 389; D = -7; ell = 5; p = 3;
beta = 0; for (b = 0, 2*N - 1, if ((b^2 - D) % (4*N) == 0, beta = b; break));
F5 = heeg_forms(N, D, ell, (ell*beta) % (2*N)); h = #F5;
cc = vector(h, k, centerlift(Mod(k - 1, p)));
an = ellan(E, vecmax([nterms(f, 620) | f <- F5]));
Z = [heeg_z(an, f) | f <- F5];
xs = vector(h, j, ellztopoint(E, sum(i = 0, h - 1, cc[i+1]*Z[(i + j - 1) % h + 1]))[1]);
f = real(prod(j = 1, h, (x - xs[j])*(x - conj(xs[j]))));
fr = Pol(apply(c -> bestappr(c, 10^200), Vec(f)));
F = fr * denominator(content(fr)); F = F / content(F);
print("F integral primitive, degree ", poldegree(F), ", irreducible: ", polisirreducible(F), ", lc = ", factor(pollead(F)));
print("max |coeff| digits: ", round(log(vecmax(apply(abs, Vec(F))))/log(10)));
print("check |f - fr| = ", exponent(f - fr));
write("P5_minpoly.txt", F);
fa = factor(F); print("factorisation degrees: ", [[poldegree(fa[i,1]), fa[i,2]] | i <- [1..#fa~]]); F = fa[1,1]; print("using factor of degree ", poldegree(F), ": ", F);
/* rational generators and saturation at 3 */
P1 = [0,0]; P2 = [1,0]; print("ellsaturation at 3: ", ellsaturation(E, [P1, P2], 3) == [P1, P2]);
/* predicted line: kernel of E(Q)/3 -> E(F_25)/3 restricted to E(F_5) */
E5 = ellinit(E, 5); print("E(F_5) = ", ellgroup(E5), "  P1 mod 5 in 3E: ", in_pE(E5, P1, 3), "  P2: ", in_pE(E5, P2, 3), "  P1-P2: ", in_pE(E5, elladd(E5, P1, ellneg(E5, P2)), 3), "  P1+P2: ", in_pE(E5, elladd(E5, P1, P2), 3));
/* split primes r = a^2 + ab + 44 b^2 with 3 | #E(F_r) */
cnt = 0; nonzero = 0; lines = Map();
{
forprime (r = 7, 200000,
  if (r == 389 || r == 7 || r == 5, next);
  if (!qfbsolve(Qfb(1, 1, 44), r), next);
  if (ellcard(ellinit(E, r)) % 3, next);
  if (pollead(F) % r == 0 || poldisc(F) % r == 0, next);
  my(R = red_points(E, F, r), Ef = R[1], pts = R[2]);
  if (R[3] != poldegree(F), print("r=", r, " not split? roots ", R[3]); next);
  my(nd = 0, ok = vector(9));
  for (k = 1, #pts, my(Pt = pts[k]); if (!in_pE(Ef, Pt, 3), nd++);
    for (a = 0, 2, for (b = 0, 2, my(Rr = elladd(Ef, ellmul(Ef, P1, a), ellmul(Ef, P2, b)));
      if (in_pE(Ef, elladd(Ef, Pt, ellneg(Ef, Rr)), 3) || in_pE(Ef, elladd(Ef, Pt, Rr), 3), ok[3*a + b + 1]++))));
  cnt++; if (nd, nonzero++);
  print("r=", r, "  E(F_r)=", ellgroup(Ef), "  roots ", #pts, "  not in 3E: ", nd, "  candidates (a,b) passing all roots: ",
        [[(i-1)\3, (i-1)%3] | i <- [1..9], ok[i] == #pts]);
  if (cnt >= 8, break));
}
print("primes used ", cnt, "; primes certifying P' not in 3E(K[5]): ", nonzero);
