/* Probe K (Claude, 2026-12-01). E = 196794cd1 = [1,-1,0,-672055191,-6705708066275] (LMFDB 196794.bf1, optimal),
   N = 2*3^2*13*29^2, rank 1, Tamagawa 4, trivial torsion, LMFDB analytic Sha = 25, q = 5 good ordinary (a_5 = 2).
   HYPOTHESIS (recorded before running): with Sha[5] = (Z/5)^2 the minimal mod-5 Kurihara length is
   k_min = rank + dim Sha[5] = 3, so EVERY length-one residue vanishes mod 5 (contrast 37a1: 9/10 nonzero).
   Falsified by any nonzero length-one residue. Length three (k_min = 3 nonvanishing) is out of reach here:
   twisted conductors N*n^2 ~ 10^17. Length-one values via twisted L-values (calibrated exactly on 37a1).
   Budget: < 90 s per run. */
read("len1_via_twists.gp");
t00 = getabstime();
E = ellinit([1,-1,0,-672055191,-6705708066275]); G = ellglobalred(E);
{
print("N=", G[1], "  Tam=", G[3], "  local c=", [[p, elllocalred(E, p)[4]] | p <- factor(G[1])[,1]~],
      "  mult [l, v(Delta)]=", [[p, valuation(E.disc, p)] | p <- factor(G[1])[,1]~, elllocalred(E, p)[1] == 1],
      "  torsion ", elltors(E)[1], "  a_5=", ellap(E, 5), "  #E(F_5)=", ellcard(E, 5));
}
{
  my(w = 0); forprime (l = 2, 3000, if (G[1] % l == 0 || l == 5, next); my(d = Mod(ellap(E, l)^2 - 4*l, 5)); if (d != 0 && !issquare(d), w = [l, lift(d)]; break));
  print("mod-5 irreducibility witness ", w);
}
A = adm(E, 8); print("admissible l: ", A, "  dims E(F_l)[5]: ", [#select(d -> d % 5 == 0, ellgroup(E, l)) | l <- A]);
nz = 0;
{
foreach(A, l, if (getabstime() - t00 > 85000, print("budget reached before l=", l); break);
  my(r = len1(E, l), b = bestappr(r[2], 100), res = lift(Mod(numerator(b), 5) / denominator(b)));
  nz += (res != 0);
  print("l=", l, "  D_l = ", r[2], "  ~ ", b, "  |imag| ", r[3], "  mod 5 = ", res, "  (", r[4], " s)"));
}
print("nonzero length-one residues: ", nz, "  ", if (nz == 0, "SURVIVES", "FALSIFIED"), "   total ", (getabstime() - t00)/1000., " s");
quit
