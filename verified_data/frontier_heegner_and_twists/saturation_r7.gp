/* Saturation of <P=(0,0), Q=(1,0)> at p on 389a1 by reduction rows (Claude, 2026-12-01).
   For primes r with p | #E(F_r) and p^2 not dividing (cyclic p-part), project P, Q onto the p-part and take
   discrete logs against a fixed generator; two rows with nonzero 2x2 determinant mod p certify that no
   nontrivial combination aP+bQ lies in pE(Q). */
E = ellinit([0,1,1,-2,0]); P = [0,0]; Q = [1,0];
sat(p) =
{
  my(rows = List(), t0 = getabstime());
  forprime (r = 2, 10^8, if (r == 389, next);
    my(Er = ellinit(E, r), n = ellcard(Er));
    if (n % p || n % p^2 == 0, next);
    my(m = n/p, g, Pr = ellmul(Er, P, m), Qr = ellmul(Er, Q, m));
    g = 0; for (k = 1, 50, my(T = ellmul(Er, random(Er), m)); if (T != [0], g = T; break));
    if (!g, next);
    my(lp = if (Pr == [0], 0, elllog(Er, Pr, g, p)), lq = if (Qr == [0], 0, elllog(Er, Qr, g, p)));
    listput(rows, [r, lp, lq]);
    if (#rows >= 2,
      for (i = 1, #rows - 1, my(d = (rows[i][2]*rows[#rows][3] - rows[i][3]*rows[#rows][2]) % p);
        if (d, return([p, rows[i], rows[#rows], d, (getabstime() - t0)/1000.])))));
}
{
foreach([48907, 48947, 48953, 48973, 48989, 48991, 49003], p, my(s = sat(p));
  print("p=", p, "  rows [r, log P, log Q]: ", s[2], " ", s[3], "  det mod p = ", s[4], "  (", s[5], " s)"));
}
