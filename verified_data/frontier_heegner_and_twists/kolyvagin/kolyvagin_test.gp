/* Mod-p reduction test of a Kolyvagin point (Claude, 2026-12-01).
   in3(Ef, Pt, p): is Pt in p E(F_r)?  (projects onto the p-Sylow subgroup and enumerates p*Sylow) */
in_pE(Ef, Pt, p) =
{
  my(n = ellcard(Ef), v = valuation(n, p), m, G, S, gens, pts);
  if (v == 0, return(1));
  m = n / p^v; G = ellgroup(Ef, , 1);   /* [d1, d2], generators */
  gens = [ellmul(Ef, g, m) | g <- G[3]];
  my(ords = [p^valuation(d, p) | d <- G[2]]);
  pts = List();
  if (#gens == 1, for (a = 0, ords[1] - 1, listput(pts, ellmul(Ef, ellmul(Ef, gens[1], a), p))),
                  for (a = 0, ords[1] - 1, for (b = 0, ords[2] - 1,
                     listput(pts, ellmul(Ef, elladd(Ef, ellmul(Ef, gens[1], a), ellmul(Ef, gens[2], b)), p)))));
  my(T = ellmul(Ef, Pt, m));
  for (i = 1, #pts, if (pts[i] == T, return(1)));
  0;
}
/* All points of E(F_r) with x-coordinate a root of F mod r (r split, F squarefree mod r) */
red_points(E, F, r) =
{
  my(Ef = ellinit(E, r), xs = polrootsmod(F, r), res = List());
  for (i = 1, #xs, my(x0 = xs[i], ys = polrootsmod(Pol([1, E.a1*x0 + E.a3, -(x0^3 + E.a2*x0^2 + E.a4*x0 + E.a6)], 'y), r));
    if (#ys, listput(res, [x0, ys[1]])));
  [Ef, Vec(res), #xs];
}
