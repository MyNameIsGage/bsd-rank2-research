/* R_gamma, eps and the hypotheses of the ordinary leading-term bound for 389a1 at q (Claude, 2026-12-01).
   Set q before reading. R_gamma = Reg_q / log_q(1+q)^2 from PARI ellpadicregulator on P=(0,0), Q=(1,0),
   at two precisions; eps = (1 - 1/alpha)^2. */
E = ellinit([0,1,1,-2,0]); B = [[0,0],[1,0]];
t0 = getabstime();
a = ellap(E, q); Nq = ellcard(E, q);
write(Str("reg_eps_", q, ".log"), "q=", q, "  isprime=", isprime(q), "  a_q=", a, "  #E(F_q)=", Nq, "  ordinary=", a % q != 0, "  nonanomalous=", Nq % q != 0, "  q>48859: ", q > 48859);
al = select(t -> valuation(t, q) == 0, polrootspadic(x^2 - a*x + q, q, 4))[1];
eps = (1 - 1/al)^2;
write(Str("reg_eps_", q, ".log"), "eps mod q = ", lift(Mod(truncate(eps), q)), "  v(eps) = ", valuation(eps, q));
{
foreach([1, 2], n,
  my(L1 = log(1 + q + O(q^(n + 3))), Rp = ellpadicregulator(E, q, n + 2, B), Rg = Rp / L1^2);
  write(Str("reg_eps_", q, ".log"), "precision n=", n, ": v(Reg_q)=", valuation(Rp, q), "  v(R_gamma)=", valuation(Rg, q),
        "  R_gamma mod q^2 = ", lift(Mod(truncate(Rg / q^valuation(Rg, q)), q^2)), "  (", (getabstime() - t0) / 1000., " s)"));
}
/* residual image: an irreducible Frobenius (nonsquare discriminant) plus the I_1 transvection at 389 */
{
forprime (l = 2, 100, if (l == 389 || l == q, next); my(d = Mod(ellap(E, l)^2 - 4*l, q));
  if (d != 0 && !issquare(d), write(Str("reg_eps_", q, ".log"), "irreducibility witness: l=", l, "  a_l^2-4l = ", ellap(E, l)^2 - 4*l, " nonsquare mod q"); break));
}
write(Str("reg_eps_", q, ".log"), "v_389(Delta_min) = ", valuation(E.disc, 389), "  (I_1: transvection, q does not divide 1)  Tamagawa = ", ellglobalred(E)[3], "  torsion = ", elltors(E)[1]);
write(Str("reg_eps_", q, ".log"), "seconds ", (getabstime() - t0) / 1000.);
