/* SS-8: independent recomputation of the split multiplicative certificate at p = 389 for 389a1   */
/* (paper sec:389 claims c3 = 355, Tate multiplier 191, Schneider regulator 232, all mod 389).     */
/* Measure at p | N with a_p = +1: mu(a + p^n Z_p) = lambda(a/p^n) (U_p-eigenvalue 1, no second   */
/* term). Riemann sum at level p^2 gives L_p mod omega_1 = T^p mod p, so c_k mod p for k < p.      */
default(parisizemax, 2000000000);
read("../signed_c2_p107/signed_gp.gp");
E = ellinit([0,1,1,-2,0]); p = 389;
check(ellap(E, p) == 1, "split multiplicative, a_p = +1");
[M, phi] = msfromell(E, 1);
w = getwalltime();
B = layerbins(M, phi, p, 1);   /* connected-period symbol s(x), j-binned */
c = vector(5, k, lift(Mod(sum(j = 0, p-1, binomial(j, k-1) * B[j+1]) / 2, p)));   /* full period = s/2 */
print("c0..c4 (full period, mod 389) = ", c, "   bins wall_ms=", getwalltime() - w);   /* Tate parameter and the normalized multiplier L = log_p(q) / (ord_p(q) log_p(1+p)) */
Ep = ellinit(E, O(p^6)); q = Ep.tate[3];
Lmult = log(q) / (valuation(q, p) * log(1 + p + O(p^6)));
print("ord_p(q) = ", valuation(q, p), "  normalized Tate multiplier mod 389 = ", lift(Mod(truncate(Lmult), p)));
P = [0, 0]; Q = [1, 0];
R = iferr(ellpadicregulator(E, p, 4, [P, Q]), err, err);
print("ellpadicregulator(E,389,4,[P,Q]) = ", R);
{if (type(R) != "t_ERROR",
  Rg = R / log(1 + p + O(p^6))^2;
  print("normalized Schneider regulator mod 389 = ", lift(Mod(truncate(Rg), p)),
        "   multiplier*regulator mod 389 = ", lift(Mod(truncate(Lmult*Rg), p))));}
print("191*232 mod 389 = ", (191*232) % 389);
quit
