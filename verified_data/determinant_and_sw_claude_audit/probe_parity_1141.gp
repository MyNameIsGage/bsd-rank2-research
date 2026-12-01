/* Parity control (Claude, 2026-12-01). 1141a1 = [1,0,0,-27,94], rank 2, c_7 = 5, q = 5.
   The suggested length-three test cannot separate Tamagawa effects: for even analytic rank the odd-length
   Kurihara numbers vanish by the functional equation (Kim, Prop. 3.14) whatever the Tamagawa product.
   PREDICTION: the length-three residue at n = 71*311*461 is 0 mod 5. This is a parity control, not a test of H3/H4'.
   Budget < 90 s. */
read("../preprint_claude_audit/probelib.gp");
t0 = getabstime();
E = ellinit([1,0,0,-27,94]); q = 5;
M0 = msfromell(E, 1); M = M0[1]; xp = M0[2];
kur3(l1, l2, l3) =
{
  my(n = l1 * l2 * l3, T1 = logtab(l1, q), T2 = logtab(l2, q), T3 = logtab(l3, q), D = 0);
  for (a = 1, n - 1, my(x1 = a % l1, x2 = a % l2, x3 = a % l3);
    if (x1 && x2 && x3, D += T1[x1] * T2[x2] * T3[x3] * mseval(M, xp, [oo, a / n])));
  D;
}
D = kur3(71, 311, 461);
print("length-three D(71*311*461) = ", D, "   mod 5 = ", modq(D, q), "   ", if (modq(D, q) == 0, "as predicted", "UNEXPECTED"));
print("seconds ", (getabstime() - t0) / 1000.);
quit
