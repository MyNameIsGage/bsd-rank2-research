/* Core-vertex prediction for the mod-p Kolyvagin class kappa_ell on 389a1 over K = Q(sqrt D) (Claude, 2026-12-01).
   Sel_p(E/K) = Sel_p(E/Q) (+) Sel_p(E^D/Q), dims (2, 1) when Sha[p] = 0.  At a Kolyvagin prime ell, swapping the
   finite for the transverse line in each sign eigenspace changes that eigenspace's dimension by -1 if the
   localisation is nonzero and by +1 if it is zero.  Hence lambda(ell) = 1 (core vertex) iff
   t+ := [E(Q)/p -> E(F_ell)/p nonzero]  and  t- := [E^D(Q)/p -> E^D(F_ell)/p nonzero].
   Prediction: kappa_ell != 0 iff t+ = t- = 1, and then kappa_ell spans ker(E(Q)/p -> E(F_ell)/p). */
\r kolyvagin_test.gp
E = ellinit([0,1,1,-2,0]); G = [[0,0],[1,0]];
corev(D, p, ells) =
{
  my(ED = ellinit(elltwist(E, D)), r = ellrank(ED), gD);
  gD = r[4]; if (r[1] != 1 || r[2] != 1, error("expected rank bounds [1, 1]"));
  if (!#gD, gD = [ellheegner(ED)]; if (gD[1]==[0] || !ellisoncurve(ED,gD[1]), error("rank-one point search failed")));
  print("E^D (D=", D, "): ", ED[1..5], "  N=", ellglobalred(ED)[1], "  ellrank -> ", r[1..2], "  gens ", gD);
  gD = ellsaturation(ED, gD, 100); print("  saturated gens: ", gD, "  heights ", [ellheight(ED, g) | g <- gD]);
  foreach(ells, l, my(El = ellinit(E, l), EDl = ellinit(ED, l));
    my(tp = !(in_pE(El, G[1], p) && in_pE(El, G[2], p)), tm = !in_pE(EDl, gD[1], p));
    print("  ell=", l, " p=", p, ":  E(F_l)=", ellgroup(El), " t+=", tp, "   E^D(F_l)=", ellgroup(EDl), " t-=", tm,
          "   predicted kappa_ell ", if (tp && tm, "NONZERO", "ZERO")));
}
corev(-7, 3, [5, 17, 41, 59, 83]);
corev(-7, 5, [19, 349]);
corev(-11, 3, [17, 29, 41]);
corev(-67, 3, [5, 41, 53]);
