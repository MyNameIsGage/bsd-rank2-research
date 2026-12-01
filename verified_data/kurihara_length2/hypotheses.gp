/* Hypothesis checks for Kim Thm 1.8 (q = 17..31) and the tame witness (q = 139, 149) on 389a1.
   Claude, 2026-12-01. Run: gp -q hypotheses.gp > hypotheses.log */
E = ellinit([0,1,1,-2,0]);
G = ellglobalred(E);
print("conductor ", G[1], "  Tamagawa product ", G[3], "  local data at 389 ", elllocalred(E, 389));
print("minimal discriminant ", E.disc, "  isogeny class size ", #ellisomat(E)[1]);
print("supersingular primes 5 <= q <= 3000: ", select(q -> ellap(E, q) == 0, primes([5, 3000])));
{
foreach([17, 19, 23, 29, 31, 139, 149], q,
  my(a = ellap(E, q), wit = 0);
  /* irreducibility witness: Frobenius at l with a_l^2 - 4l a nonsquare mod q */
  forprime(l = 2, 10^4, if(l == q || l == 389, next);
    my(d = Mod(ellap(E, l)^2 - 4*l, q)); if(d != 0 && !issquare(d), wit = [l, lift(d)]; break));
  print("q=", q, "  a_q=", a, "  #E(F_q)=", ellcard(E, q),
        "  type=", if(a % q == 0, "supersingular", if(ellcard(E, q) % q == 0, "ordinary anomalous", "ordinary nonanomalous")),
        "  nonsquare-discriminant Frobenius (l, d_l)=", wit));
}
quit
