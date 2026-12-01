/* Probe H4' (Claude, 2026-12-01). Rank one, q = 5.
   Test curve  E1 = [0,-1,1,49,-55], N = 1113 = 3*7*53, c_7 = 5, trivial torsion, a_5 = -1.
   Control     E0 = 37a1 = [0,0,1,-1,0], Tamagawa 1, trivial torsion.
   HYPOTHESIS H4' (recorded before running): at rank one the minimal mod-q length k_min is 1 when q does not divide
   Tam and Sha[q] = 0, but a Tamagawa factor removes every length: all length-one residues vanish on E1, while
   some length-one residue is nonzero on E0. (Sha[q] = (Z/q)^2 at rank one would instead move k_min to 3; the
   smallest such curve, 196794cd1, is beyond the 90 s bound.)
   Falsified by: a nonzero length-one residue on E1, or none among the first 10 on E0. Budget < 90 s. */
read("../preprint_claude_audit/probelib.gp");
t0 = getabstime(); q = 5;
{
foreach([[[0,-1,1,49,-55], "E1 (c_7=5)"], [[0,0,1,-1,0], "E0 37a1 control"]], c,
  my(E = ellinit(c[1]), G = ellglobalred(E), M0 = msfromell(E, 1), M = M0[1], xp = M0[2], A, k1, R, Lp, sha);
  R = matdet(ellheightmatrix(E, ellsaturation(E, ellrank(E)[4], 1000)));
  Lp = lfun(E, 1, 1);
  sha = Lp * elltors(E)[1]^2 / (if (E.disc > 0, 2, 1) * E.omega[1] * R * G[3]);
  print(c[2], ": N=", G[1], " Tam=", G[3], " local=", apply(p -> [p, elllocalred(E, p)[4]], factor(G[1])[,1]~),
        " mult [l,v(Delta)]=", apply(p -> [p, valuation(E.disc, p)], select(p -> elllocalred(E, p)[1] == 1, factor(G[1])[,1]~)),
        " rank=", ellanalyticrank(E)[1], " Sha_an=", sha, " a_5=", ellap(E, 5), " irr=", irrwit(E, q), " calib=", calib(E, M, xp, 8));
  A = admissible(E, q, 10);
  k1 = vector(#A, i, modq(kur1(M, xp, A[i][1], q), q));
  print("   admissible l: ", apply(x -> x[1], A), "   dims ", apply(x -> x[3], A));
  print("   length-one residues mod 5: ", k1, "   nonzero: ", #select(x -> x != 0, k1)));
}
print("seconds ", (getabstime() - t0) / 1000.);
quit
