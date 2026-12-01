/* Sakamoto's standing hypotheses (p-Selmer group and modular symbols, read at source: p > 3, (a) good ordinary,
   (b) surjective, (c) p does not divide #E(F_p) * prod Tam_l) at the seven determinant-calibration primes on 389a1.
   Claude, 2026-12-01. Surjectivity: an irreducible Frobenius plus the I_1 transvection at 389 (v_389(Delta) = 1). */
E = ellinit([0,1,1,-2,0]); G = ellglobalred(E);
{
foreach([5,7,17,19,23,29,31], q,
  my(a = ellap(E, q), Nq = ellcard(E, q), w = 0);
  forprime (l = 2, 200, if (l == 389 || l == q, next); my(d = Mod(ellap(E, l)^2 - 4*l, q)); if (d != 0 && !issquare(d), w = [l, lift(d)]; break));
  print("q=", q, "  p>3: ", q > 3, "  (a) ordinary a_q=", a, ": ", a % q != 0,
        "  (b) irreducible Frobenius ", w, " + I_1 transvection (v_389(Delta)=", valuation(E.disc, 389), ")",
        "  (c) #E(F_q)=", Nq, " Tam=", G[3], ": ", (Nq * G[3]) % q != 0,
        "  ALL: ", q > 3 && a % q != 0 && w != 0 && (Nq * G[3]) % q != 0));
}
quit
