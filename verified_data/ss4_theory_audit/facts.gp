/* SS-4 audit: every numerical fact about 389a1 that ss_389a_theory_claude_audit.md leans on.
   Run: gp -q facts.gp > facts.log */
default(parisize, 200000000);
E = ellinit([0,1,1,-2,0]);
G = ellglobalred(E);
print("conductor N = ", ellglobalred(E)[1], "   minimal disc = ", E.disc, "   disc>0 (two real components): ", E.disc > 0);
print("root number w(E) = ", ellrootno(E));
print("analytic rank (ellanalyticrank) = ", ellanalyticrank(E)[1]);
print("Tamagawa product = ", G[3], "   local data at 389 (Kodaira, c_389): ", elllocalred(E, 389)[2], ", ", elllocalred(E, 389)[4]);
print("torsion = ", elltors(E)[1], "   regulator of <(0,0),(1,0)> = ", matdet(ellheightmatrix(E, [[0,0],[1,0]])));
print("v_389(j) = ", valuation(E.j, 389), "   v_389(Delta) = ", valuation(E.disc, 389));
print("isogeny class size (ellisomat) = ", #ellisomat(E)[1]);
print("388 = ", factor(388), "   a_2 = ", ellap(E, 2), "   a_97 = ", ellap(E, 97));
P = [107, 599, 1049, 2957, 6661, 8263, 9397, 9551, 14633, 15101, 28591, 30671, 30869, 31799, 34781, 36263, 45161];
print("a_p at the 17 primes: ", vector(#P, i, ellap(E, P[i])));
S = select(p -> ellap(E, p) == 0, primes([3, 49009]));
print("all odd supersingular p < 49009: ", #S, " primes; equal to the list: ", S == P);
/* Functional-equation sign used in Pollack Thm 5.13 (eps_N, with w_N f = -eps_N f).
   Test on modular symbols at m = 107^2: lambda(a/m) = s * lambda(b/m), b = -(N a)^{-1} mod m,
   for a single sign s over all units a. */
[M, xp] = msfromell(E, 1);
lam(x) = mseval(M, xp, [oo, x]);
m = 107^2; N = 389; sg = Set();
for (a = 1, m - 1, if (gcd(a, m) == 1, b = lift(-1 / Mod(N * a, m)); u = lam(a / m); v = lam(b / m); if (v != 0, sg = setunion(sg, [u / v]), if (u != 0, sg = setunion(sg, ["v=0,u!=0"])))));
print("Atkin-Lehner test lambda(a/m)/lambda(-(Na)^-1/m) over all units a mod 107^2: ", sg);
