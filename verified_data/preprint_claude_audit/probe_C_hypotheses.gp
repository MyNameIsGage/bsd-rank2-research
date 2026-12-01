/* Probe C (Claude, 2026-12-01): hypotheses of Kim Thm 1.8 at q = 5 for 2834d1 and 1141a1, and feasibility of
   modular symbols at the levels of 194040.cu1 and 53295337.a1 (bounded at 85 s). */
inert(E, q) = { my(F = factor(ellglobalred(E)[1])[,1]~, out = List());
  foreach(F, l, my(lr = elllocalred(E, l)); if (lr[1] == 1, listput(out, [l, valuation(E.disc, l), valuation(E.disc, l) % q != 0]))); Vec(out) };
{
foreach([[[1,-1,1,-8109,-279017], "2834d1"], [[1,0,0,-27,94], "1141a1"]], c,
  my(E = ellinit(c[1]));
  print(c[2], ": multiplicative primes [l, v_l(Delta_min), q does not divide v] at q=5: ", inert(E, 5),
        "  (an I_n fibre with 5 not dividing n gives a transvection; with irreducibility the image contains SL_2(F_5))"));
}
/* Index of Gamma_0(N) measures the size of the modular-symbol space */
idx(N) = N * prod(i = 1, #factor(N)~, 1 + 1 / factor(N)[i, 1]);
print("index of Gamma_0(N): 389 -> ", idx(389), ", 1141 -> ", idx(1141), ", 2834 -> ", idx(2834), ", 194040 -> ", idx(194040), ", 53295337 -> ", idx(53295337));
t = getabstime();
r = iferr(alarm(85, msinit(194040, 2, 1)); "finished", e, Str("aborted: ", errname(e)));
print("msinit(194040,2,1) within 85 s: ", r, "  (", (getabstime() - t) / 1000., " s)");
quit
