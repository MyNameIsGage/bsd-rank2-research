/* Independent PARI check of the ordinary leading-term inputs on 389a1 at a prime q (Claude, 2026-12-01).
   Uses only PARI's built-in p-adic routines (ellpadicbsd, ellpadicL, ellpadicregulator), not the
   unit-disk summation of the Codex certificate. Reports, modulo q:
     R_gamma = Reg_q / log_q(1+q)^2       (ellpadicregulator, basis P=(0,0), Q=(1,0))
     eps     = (1 - 1/alpha)^2            (unit root alpha of x^2 - a_q x + q)
     [r, Lp] = ellpadicbsd(E, q, n)       (PARI: Lp ~ Reg_q * #Sha, Euler factor and Tamagawa/torsion removed)
     d2      = ellpadicL(E, q, n, 0, 2)   (second derivative at the trivial character)
   Input: set q and n before reading this file. */
E = ellinit([0,1,1,-2,0]); B = [[0,0],[1,0]];
t0 = getabstime();
a = ellap(E, q);
print("q=", q, "  a_q=", a, "  #E(F_q)=", ellcard(E, q), "  ordinary=", a % q != 0, "  nonanomalous=", ellcard(E, q) % q != 0);
al = select(t -> valuation(t, q) == 0, polrootspadic(x^2 - a*x + q, q, n + 2))[1];
eps = (1 - 1/al)^2;
L1 = log(1 + q + O(q^(n + 3)));
Rp = ellpadicregulator(E, q, n + 2, B);
Rg = Rp / L1^2;
print("v(Reg_q)=", valuation(Rp, q), "  v(R_gamma)=", valuation(Rg, q), "  R_gamma mod q = ", lift(Mod(truncate(Rg / q^valuation(Rg, q)), q)), "  (",(getabstime()-t0)/1000., " s)");
print("eps mod q = ", lift(Mod(truncate(eps), q)), "   v(eps)=", valuation(eps, q));
bsd = ellpadicbsd(E, q, n);
print("ellpadicbsd: r=", bsd[1], "  v(Lp)=", valuation(bsd[2], q), "  (",(getabstime()-t0)/1000., " s)");
ratio = bsd[2] / Rp;
print("Lp / Reg_q = ", ratio, "   (p-adic BSD predicts #Sha = 1)");
d2 = ellpadicL(E, q, n, 0, 2);
print("d2 = L_p''(0): v=", valuation(d2, q), "  d2 / (eps * Reg_q) = ", d2 / (eps * Rp), "  (",(getabstime()-t0)/1000., " s)");
c2 = d2 / (2 * L1^2);
print("c2 := d2 / (2 log(1+q)^2): v=", valuation(c2, q), "  unit part mod q = ", lift(Mod(truncate(c2 / q^valuation(c2, q)), q)),
      "   c2/(eps R_gamma) = ", c2 / (eps * Rg));
print("seconds ", (getabstime() - t0) / 1000.);
