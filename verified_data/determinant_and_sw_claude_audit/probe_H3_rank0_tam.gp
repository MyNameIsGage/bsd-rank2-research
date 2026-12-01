/* Probe H3 (Claude, 2026-12-01). E = [0,1,1,-16,-41], N = 3219 = 3*29*37, rank 0, c_3 = 5, trivial torsion,
   q = 5 good ordinary (a_5 = -1).
   HYPOTHESIS H3 (recorded before running): a Tamagawa factor and a Sha factor are indistinguishable at
   length 0 but separate at length 2.
     (a) delta_1 = M+(0) has v_5 = 1 (Sha_an = 1, v_5(Tam) = 1);
     (b) EVERY length-two residue vanishes mod 5 (d^(infinity) = v_5(Tam) = 1 bounds every Kurihara number),
   whereas on 2834d1 (Sha[5] = (Z/5)^2, Tam = 1) 8/15 length-two residues were nonzero.
   Falsified by: v_5(delta_1) != 1, or any nonzero length-two residue among the 15 pairs. Budget < 90 s. */
read("../preprint_claude_audit/probelib.gp");
t0 = getabstime();
E = ellinit([0,1,1,-16,-41]); q = 5;
G = ellglobalred(E);
{
print("N=", G[1], "  Tamagawa=", G[3], "  local c=", apply(p -> [p, elllocalred(E, p)[4]], factor(G[1])[,1]~),
      "  multiplicative [l, v_l(Delta)]: ", apply(p -> [p, valuation(E.disc, p)], select(p -> elllocalred(E, p)[1] == 1, factor(G[1])[,1]~)));
L1 = lfun(E, 1); cinf = if (E.disc > 0, 2, 1);
print("rank ", ellanalyticrank(E)[1], "  torsion ", elltors(E)[1], "  Sha_an = ", L1 * elltors(E)[1]^2 / (cinf * E.omega[1] * G[3]),
      "  a_5=", ellap(E, 5), "  irr witness ", irrwit(E, q));
}
M0 = msfromell(E, 1); M = M0[1]; xp = M0[2];
print("calibration [max error, nonzero] ", calib(E, M, xp, 12));
d1 = mseval(M, xp, [oo, 0]);
print("(a) delta_1 = ", d1, "  (L/Omega_0 = ", L1 / E.omega[1], ")  v_5 = ", valuation(d1, 5), "  ", if (valuation(d1, 5) == 1, "SURVIVES", "FALSIFIED"));
A = admissible(E, q, 6);
print("admissible [l, a_l, dim]: ", A);
nz = 0;
{
for (j = 2, #A, for (i = 1, j - 1,
  my(D = kur2(M, xp, A[i][1], A[j][1], q), r = modq(D, q)); nz += (r != 0);
  print("  pair ", A[i][1], " ", A[j][1], "  D=", D, "  D mod 5=", r)));
}
print("(b) nonzero length-two residues: ", nz, " of ", #A * (#A - 1) / 2, "  ", if (nz == 0, "SURVIVES", "FALSIFIED"));
print("seconds ", (getabstime() - t0) / 1000.);
quit
