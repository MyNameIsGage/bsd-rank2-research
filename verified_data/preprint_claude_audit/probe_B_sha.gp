/* Probe B (Claude, 2026-12-01). Curve 2834d1 = [1,-1,1,-8109,-279017] (LMFDB 2834.e1): N = 2*13*109 semistable,
   rank 0, trivial torsion, analytic Sha = 25, q = 5 good.
   HYPOTHESES (falsifiable; recorded before running):
   B1  delta_1 = M+(0) = 0 mod 5, with v_5 = 2 (Sha_an = 25, no 5 in torsion or Tamagawa).
   B2  every length-one residue delta_l = 0 mod 5 (odd length, even analytic rank).
   H2  Nontrivial Sha[5] does NOT kill the length-two layer: some length-two residue is nonzero mod 5
       (Kim Thm 1.8: Sel finite of length 2 = d^(0) - d^(infty) with d^(0) = 2 forces d^(2) = 0). Falsified if all vanish.
   H2' The zero relation among admissible primes is an equivalence relation once primes adjacent to all others
       are removed (a 2-dim Selmer group mapping to lines gives slope classes in P^1(F_5)). Falsified by a
       non-transitive triple. Budget: < 90 s. */
read("probelib.gp");
t0 = getabstime();
E = ellinit([1,-1,1,-8109,-279017]); q = 5;
G = ellglobalred(E);
print("N=", G[1], " factor ", factor(G[1]), " Tamagawa ", G[3], " torsion ", elltors(E)[1], " disc sign ", sign(E.disc));
L1 = lfun(E, 1); Om0 = E.omega[1]; cinf = if (E.disc > 0, 2, 1);
print("analytic rank ", ellanalyticrank(E)[1], "  Sha_an = L*T^2/(c_inf Om0 Tam) = ", L1 * elltors(E)[1]^2 / (cinf * Om0 * G[3]));
print("a_5 ", ellap(E, 5), "  #E(F_5) ", ellcard(E, 5), "  irr witness ", irrwit(E, q));
M0 = msfromell(E, 1); M = M0[1]; xp = M0[2];
print("calibration [max error, nonzero paths] over 16 closed paths: ", calib(E, M, xp, 16));
d1 = mseval(M, xp, [oo, 0]);
print("B1 delta_1 = M+(0) = ", d1, "  (L/Om0 = ", L1 / Om0, ")  v_5 = ", valuation(d1, 5), "  ", if (valuation(d1, 5) == 2, "SURVIVES", "FALSIFIED"));
A = admissible(E, q, 6);
print("admissible [l, a_l, dim E(F_l)[q]]: ", A);
k1 = vector(#A, i, modq(kur1(M, xp, A[i][1], q), q));
print("B2 length-one residues: ", k1, "  ", if (k1 == vector(#A), "SURVIVES", "FALSIFIED"));
Z = matrix(#A, #A); nz = 0;
{
for (j = 2, #A, for (i = 1, j - 1,
  my(D = kur2(M, xp, A[i][1], A[j][1], q), r = modq(D, q));
  Z[i, j] = Z[j, i] = (r == 0); nz += (r != 0);
  print("  pair ", A[i][1], " ", A[j][1], "  D=", D, "  D mod 5=", r)));
}
print("H2 nonzero length-two residues: ", nz, " of ", #A * (#A - 1) / 2, "  ", if (nz > 0, "SURVIVES", "FALSIFIED"));
/* H2': transitivity after removing universal vertices */
univ = select(i -> sum(j = 1, #A, if (j != i, Z[i, j], 0)) == #A - 1, [1..#A]);
bad = 0;
{
for (i = 1, #A, for (j = 1, #A, for (k = 1, #A,
  if (#Set([i, j, k]) == 3 && !setsearch(Set(univ), i) && !setsearch(Set(univ), j) && !setsearch(Set(univ), k)
      && Z[i, j] && Z[j, k] && !Z[i, k], bad++))));
}
print("H2' universal vertices ", univ, "  non-transitive ordered triples ", bad, "  ", if (bad == 0, "SURVIVES", "FALSIFIED"));
print("zero matrix ", Z);
print("seconds ", (getabstime() - t0) / 1000.);
quit
