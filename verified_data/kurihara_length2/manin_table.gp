/* Export the plus modular symbol of 389a1 on the 390 Manin symbols of P^1(Z/389).
   Index c (0 <= c < 389) is the class (c:1), represented by g = [1,0; c,1], whose image of
   {0 -> oo} is the path {0 -> 1/c}; index 389 is (1:0), g = [0,-1; 1,0], path {oo -> 0}.
   Values are PARI mseval of msfromell(E,1) (identity-component real period units).
   New code (Claude, 2026-12-01). Run: gp -q manin_table.gp > manin_table.txt */
E = ellinit([0,1,1,-2,0]); N = ellglobalred(E)[1];
M0 = msfromell(E, 1); M = M0[1]; xp = M0[2];
T = vector(N + 1);
T[1] = mseval(M, xp, [0, oo]);
for (c = 1, N - 1, T[c + 1] = mseval(M, xp, [0, 1/c]));
T[N + 1] = mseval(M, xp, [oo, 0]);
print("N ", N);
print("denominators ", Set(apply(denominator, T)));
print("gcd ", content(T));
print("TABLE ", T);
/* random control fractions for the Python evaluator: a/n with mseval([oo, a/n]) */
setrand(20261201);
for (i = 1, 3000, n = random(10^12) + 2; a = random(n - 1) + 1; print("CTRL ", a, " ", n, " ", mseval(M, xp, [oo, a/n])));
for (i = 1, 1000, n = random(10^5) + 2; a = random(n - 1) + 1; print("CTRL ", a, " ", n, " ", mseval(M, xp, [oo, a/n])));
quit
