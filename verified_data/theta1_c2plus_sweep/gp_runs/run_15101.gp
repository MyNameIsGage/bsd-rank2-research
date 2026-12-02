P=15101;
/* Independent theta_1 bins by mseval (no Manin table, no C), reusing layerbins from */
/* ../../signed_c2_p107/signed_gp.gp: j by walking powers of 1+p times Teichmuller lifts. */
/* Input: P (prime). Writes "p c2conn S0 S1modp sha" and the bins to gp_bins_<P>.txt. */
default(parisizemax, 4000000000);
read("../../signed_c2_p107/signed_gp.gp");
E = ellinit([0,1,1,-2,0]); [M, phi] = msfromell(E, 1);
check(ellap(E, P) == 0, "supersingular");
w = getwalltime();
B = layerbins(M, phi, P, 1);
S = vector(4, k, sum(j = 0, P-1, binomial(j, k-1) * B[j+1]));
check(S[1] == 0, "S_0");
c = vector(4, k, lift(Mod(-S[k], P)));
write(Str("gp_bins_", P, ".txt"), B);
print("p=", P, " gp_c0..c3=", c, " S1modp=", S[2] % P, " wall_ms=", getwalltime() - w);
quit
