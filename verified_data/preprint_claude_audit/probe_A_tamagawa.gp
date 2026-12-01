/* Probe A (Claude, 2026-12-01). Curve 1141a1 = [1,0,0,-27,94] (LMFDB 1141.a1): rank 2, Tamagawa product 5,
   trivial torsion, Sha_an = 1, q = 5 good.
   HYPOTHESIS H1 (falsifiable; recorded before running): q | Tam(E) forces EVERY length-two residue
   D_{l1 l2} = 0 mod q, including pairs whose local slopes differ (Kim Conj. 1.9 / Castella-Sano Thm B:
   d^(infty) = ord_q Tam = 1). So the equal-slope law of 389a1 does NOT hold as stated when q | Tam.
   Falsified by: any pair with D != 0 mod 5. Budget: < 90 s. */
read("probelib.gp");
t0 = getabstime();
E = ellinit([1,0,0,-27,94]); q = 5;
G = ellglobalred(E);
print("N=", G[1], " factor ", factor(G[1]), " Tamagawa ", G[3], " local ", apply(p -> [p, elllocalred(E, p)[4]], factor(G[1])[,1]~));
print("analytic rank ", ellanalyticrank(E)[1], "  torsion ", elltors(E)[1], "  a_5 ", ellap(E, 5), "  #E(F_5) ", ellcard(E, 5), "  irr witness ", irrwit(E, q));
R = ellrank(E); pts = ellsaturation(E, R[4], 1000);
print("rank bounds ", R[1..2], "  points ", pts, "  regulator ", matdet(ellheightmatrix(E, pts)));
M0 = msfromell(E, 1); M = M0[1]; xp = M0[2];
print("calibration [max error, nonzero paths] over 20 closed paths: ", calib(E, M, xp, 20));
A = admissible(E, q, 7);
print("admissible [l, a_l, dim E(F_l)[q]]: ", A);
S = vector(#A, i, slope(E, pts, q, A[i][1]));
print("slopes [lambda_P : lambda_Q]: ", S);
nz = 0; ndiff = 0; rows = List();
{
for (j = 2, #A, for (i = 1, j - 1,
  my(D = kur2(M, xp, A[i][1], A[j][1], q), r = modq(D, q), same = (S[i] == S[j] || S[i] == [0,0] || S[j] == [0,0]));
  listput(rows, [A[i][1], A[j][1], D, r, same]); nz += (r != 0); ndiff += !same;
  print("  pair ", A[i][1], " ", A[j][1], "  D=", D, "  D mod 5=", r, "  equal-slope=", same)));
}
print("RESULT pairs=", #rows, " nonzero_mod_q=", nz, " pairs_with_distinct_slopes=", ndiff, "  H1 ", if (nz == 0, "SURVIVES", "FALSIFIED"));
print("seconds ", (getabstime() - t0) / 1000.);
quit
