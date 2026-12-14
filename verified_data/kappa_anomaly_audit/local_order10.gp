\\ Independent local check of the order-ten algebra (order10.md), by [CLAUDE].
\\ Model Y^2 = X^3 - 2X + B over Z_5, U = (X,Y) with (X,Y) = (1,2) mod 5.
\\ (I)  t(5U) = -X(5U)/Y(5U) == 2B (mod 25)            for all X mod 25, B mod 25.
\\ (II) if v(t(5U)) >= 3 and B = 25b:  log_5(X(5U) psi5(U)^2) == 75 b (mod 125)
\\      (the "numerator" a_W up to a unit 50th power), for all X,B mod 125.
\\ (III) Taylor data of psi5 at (X,B) = (1,0): value, d/dX, d/dB.
p = 5; pr = 12;
pt(X, B) = { my(Y = sqrt(X^3 - 2*X + B + O(p^pr))); if(Mod(truncate(Y), p) != 2, Y = -Y); [X + O(p^pr), Y]; }
{
  my(bad1 = 0, n1 = 0, bad2 = 0, n2 = 0, nsplit = 0, E, U, W, t, B, X, ps);
  for(xi = 0, 4, for(bi = 0, 4,
    X = 1 + 5*xi; B = 5*bi;
    E = ellinit([0,0,0,-2,B]); U = pt(X, B); W = ellmul(E, U, 5);
    t = -W[1]/W[2]; n1++;
    if(valuation(t - 2*B, p) < 2, bad1++; print("I fails at ", [X,B], " t=", t))));
  print("(I) classes mod 25: ", n1, "  failures: ", bad1);
  for(xi = 0, 24, for(bi = 0, 24,
    X = 1 + 5*xi; B = 5*bi;
    E = ellinit([0,0,0,-2,B]); U = pt(X, B); W = ellmul(E, U, 5);
    t = -W[1]/W[2];
    if(valuation(t, p) >= 3,
      nsplit++;
      if(B % 25 == 0,
        n2++; ps = subst(elldivpol(E, 5), 'x, U[1]);
        if(valuation(log(W[1]*ps^2) - 75*(B/25), p) < 3, bad2++; print("II fails at ", [X,B]))))));
  print("(II) classes mod 125 with v(t(5U))>=3: ", nsplit, ", of which B=0 mod 25: ", n2, "  failures: ", bad2);
  my(q = 32*(x^3-2*x+'B)^2*(x^6-10*x^4+20*'B*x^3-20*x^2+8*'B*x-8*'B^2+8) - (3*x^4-12*x^2+12*'B*x-4)^3);
  print("(III) psi5 own formula == PARI elldivpol at B=7: ", subst(q,'B,7) == elldivpol(ellinit([0,0,0,-2,7]),5));
  print("(III) [psi5, dX, dB] at (1,0): ", [subst(subst(q,'B,0),x,1), subst(subst(deriv(q,x),'B,0),x,1), subst(subst(deriv(q,'B),'B,0),x,1)]);
  my(E0 = ellinit([0,0,0,-2,0], 5)); print("(IV) order of (1,2) on Y^2=X^3-2X mod 5: ", ellorder(E0, [Mod(1,5),Mod(2,5)]), ", #E(F5)=", ellcard(E0));
}
