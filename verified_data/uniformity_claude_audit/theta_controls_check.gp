/* Independent recheck of the deep-dive's theta-control table (Claude).
   Models from LMFDB (709a1 = 709.a1, 17856j1 = 17856.b1, 65088bm1 = 65088.m1); the project's
   theta_controls.log was read as data only for the expected values.
   Basis: ellrank points saturated at all primes < 1000 (LMFDB generators not used).
   E2 by own Cartier coefficients for y^2 = f(x), f = x^3 + b2/4 x^2 + b4/2 x + b6/4:
   E2 = b2 + 12 B/A, A = [x^(q-1)] f^((q-1)/2), B = [x^(q-2)] f^((q-1)/2); theta E2 = (E2^2 - c4)/12.
   Regulator: PARI ellpadicregulator, R_gamma = R / log_q(1+q)^2. */
default(parisizemax, 3*10^9);
ctl(a, q, expect) =
{
  my(E = ellminimalmodel(ellinit(a)), N = ellglobalred(E)[1], rk = ellrank(E), B, R, X, v, f, F, A, Bc, e2, th);
  B = ellsaturation(E, rk[4], 1000);
  f = Mod(1, q) * (x^3 + E.b2/4*x^2 + E.b4/2*x + E.b6/4); F = f^((q-1)/2);
  A = polcoef(F, q-1); Bc = polcoef(F, q-2); e2 = E.b2 + 12*Bc/A; th = (e2^2 - E.c4)/12;
  R = ellpadicregulator(E, q, 8, B); X = R / log(1 + q + O(q^12))^2; v = valuation(X, q);
  print(a, " N=", N, " rank bounds [", rk[1], ",", rk[2], "] c4=", E.c4, " a_q=", ellap(E, q),
        " E2=", lift(e2), " thetaE2=", lift(th), " v(R_gamma)=", v, " unit=", lift(Mod(truncate(X/q^v), q)));
  print("   expected (project log): ", expect);
}
ctl([0,-1,1,-2,0], 7, "trace -4, c4 112, E2 0, theta 0, v 2, unit 1");
ctl([0,0,0,-3084,141296], 757, "trace -26, c4 148032, E2 14, theta 297, v 2, unit 261");
ctl([0,0,0,6,574], 5, "trace -3, c4 -288, E2 3, theta 1, v 5, unit 3");
quit;
