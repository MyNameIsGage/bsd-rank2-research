/* SS-6 probe (<= 90 s): do the hypotheses of the theta_1 certificate hold for 446d1 at p = 19, 61?
   Checks: model provenance, minimal model and discriminant valuations (Tate-curve transvection at
   l | N needs p not dividing v_l(Delta_min)), isogeny class size (no rational p-isogeny), rank and
   torsion, root number, Tamagawa numbers, p not dividing #E~(F_p) = p+1, integrality of every
   theta_1 symbol value, exact S_0 = 0, and the full-period c_2^+ (kappa = 2 measured in SS-4). */
default(parisizemax, 2000000000);
E = ellinit([1,-1,0,-4,4]); gr = ellglobalred(E); W = msfromell(E, 1);
print("model [1,-1,0,-4,4]: a_7=", ellap(E,7), " a_3001=", ellap(E,3001), " (repo receipts -4, 38)");
{
print("minimal (change = ", gr[2], ")  N=", gr[1], "  Delta_min=", factor(ellminimalmodel(E).disc),
      "  local data per l=2,223 [f, kodaira (4+n means I_n), (u,r,s,t) slot, c_l]: ", vector(#gr[5], i, [gr[5][i][1], gr[5][i][2], gr[5][i][3], gr[5][i][4]]));
print("semistable (N squarefree): ", issquarefree(gr[1]), "  isogeny class size: ", #ellisomat(E)[1],
      "  root number: ", ellrootno(E), "  analytic rank: ", ellanalyticrank(E)[1]);
}
R = ellrank(E); print("ellrank: ", R[1..3], "  torsion: ", elltors(E)[1], "  Tam: ", gr[3]);
{
foreach([19, 61], p,
  my(q = p^2, H = vector(p), j, v, den = 1, S, c2, vD = [valuation(ellminimalmodel(E).disc, l) | l <- factor(gr[1])[,1]~]);
  for (a = 1, q - 1, if (a % p == 0, next);
    v = mseval(W[1], W[2], [oo, a/q]); den = lcm(den, denominator(v));
    j = (lift(Mod(a, q)^(1 - p)) - 1) / p; H[j + 1] += v);
  S = vector(4, m, sum(jj = 0, p - 1, binomial(jj, m - 1) * H[jj + 1]));
  c2 = Mod(-S[3], p) / 2;
  print("p=", p, ": a_p=", ellap(E,p), "  p | (p+1)? ", (p+1) % p == 0, "  v_l(Delta_min) for l|N: ", vD,
        "  p divides some? ", vecsum([v % p == 0 | v <- vD]) > 0,
        "  symbol denominators lcm=", den, "  S0 (exact)=", S[1], "  S1 mod p=", S[2] % p,
        "  c2_full^+ = -S2/2 mod p = ", lift(c2), "  unit: ", c2 != 0));
}
quit
