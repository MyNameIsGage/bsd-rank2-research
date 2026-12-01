/* Mod-p Kolyvagin class kappa_ell over K = Q(sqrt D) (h_K = 1, u = 1) for an optimal curve E of conductor N.
   (Claude, 2026-12-01.)  P' = sum_i c_i sigma^i y_ell with c_i = i centred mod p; P' = D_ell y_ell mod pE(K[ell]),
   and P' is fixed by sigma^p, so x(P') lies in a degree-p subfield.  The minimal polynomial of x(P') is
   reconstructed from its conjugates at two precisions (must agree exactly); then at primes r split in K with
   F splitting completely mod r and p | #E(F_r), the reductions +-P' are tested for membership in pE(F_r) and
   against R = a G1 + b G2 for all (a, b) in F_p^2 (G = rational generators).  Since E(K[ell])[p] = 0 is checked
   separately, P' not in pE(F_r) at one such r proves kappa_ell != 0. */
\r heegner_lib.gp
\r kolyvagin_test.gp
kol_minpoly(E, N, D, ell, p, dig) =
{
  my(beta = 0, F, h, cc, an, Z, xs, f, fr);
  for (b = 0, 2*N - 1, if ((b^2 - D) % (4*N) == 0, beta = b; break));
  F = heeg_forms(N, D, ell, (ell*beta) % (2*N)); h = #F;
  if (h != ell + 1, error("h != ell+1"));
  localprec(dig + 30);
  cc = vector(h, k, centerlift(Mod(k - 1, p)));
  an = ellan(E, vecmax([nterms(f, dig + 30) | f <- F]));
  Z = [heeg_z(an, f) | f <- F];
  my(tr = latcoords(E, vecsum(Z)));
  xs = vector(h, j, ellztopoint(E, sum(i = 0, h - 1, cc[i+1]*Z[(i + j - 1) % h + 1]))[1]);
  /* distinct conjugates of x(P'): j and j + p give the same point */
  f = real(prod(j = 1, p, (x - xs[j])*(x - conj(xs[j]))));
  fr = Pol(apply(c -> bestappr(c, 10^(dig\3)), Vec(f)));
  [fr, exponent(f - fr), tr~, #an];
}
kol_run(E, N, D, ell, p, G, digs, nprimes) =
{
  my(t0 = getabstime(), A = kol_minpoly(E, N, D, ell, p, digs[1]), B = kol_minpoly(E, N, D, ell, p, digs[2]));
  print("== E=", E[1..5], " N=", N, " D=", D, " ell=", ell, " p=", p, "  a_ell=", ellap(E, ell));
  print("Tr y_ell lattice coords (torsion check): ", round(B[3]), "  dev ", exponent(B[3] - round(B[3])), "  terms ", B[4]);
  print("two-precision agreement of min poly (", digs, " digits): ", A[1] == B[1], "   fit error 2^", B[2]);
  my(Fx = B[1] * denominator(content(B[1])), fa);
  Fx = Fx / content(Fx); fa = factor(Fx);
  print("factor degrees/mult: ", [[poldegree(fa[i,1]), fa[i,2]] | i <- [1..#fa~]], "   log10 max coeff ", round(log(vecmax(apply(abs, Vec(Fx))))/log(10)));
  my(Fp = fa[1,1]);
  write(Str("minpoly_D", -D, "_l", ell, "_p", p, ".txt"), Fp);
  /* local prediction: kernel of E(Q)/p -> E(F_ell)/p */
  my(El = ellinit(E, ell), pred = List());
  for (a = 0, p - 1, for (b = 0, p - 1, if ([a, b] == [0, 0], next);
     if (in_pE(El, elladd(El, ellmul(El, G[1], a), ellmul(El, G[2], b)), p), listput(pred, [a, b]))));
  print("E(F_ell) = ", ellgroup(El), "   predicted kernel of E(Q)/p -> E(F_ell)/p: ", pred);
  my(cnt = 0, nz = 0, surv = vector(p^2, i, 1));
  forprime (r = 3, 10^7,
    if (N % r == 0 || r == ell || r == p || kronecker(D, r) != 1, next);
    if (pollead(Fp) % r == 0 || poldisc(Fp) % r == 0, next);
    my(R = red_points(E, Fp, r), Ef = R[1], pts = R[2]);
    if (R[3] != poldegree(Fp) || ellcard(Ef) % p, next);
    my(nd = 0, ok = vector(p^2));
    for (k = 1, #pts, my(Pt = pts[k]); if (!in_pE(Ef, Pt, p), nd++);
      for (a = 0, p - 1, for (b = 0, p - 1, my(Rr = elladd(Ef, ellmul(Ef, G[1], a), ellmul(Ef, G[2], b)));
        if (in_pE(Ef, elladd(Ef, Pt, ellneg(Ef, Rr)), p) || in_pE(Ef, elladd(Ef, Pt, Rr), p), ok[p*a + b + 1]++))));
    for (i = 1, p^2, if (ok[i] < #pts, surv[i] = 0));
    cnt++; if (nd, nz++);
    print("  r=", r, "  E(F_r)=", ellgroup(Ef), "  roots ", #pts, "  not in pE: ", nd);
    if (cnt >= nprimes, break));
  print("primes ", cnt, ", certifying kappa != 0: ", nz, ";  (a,b) with P' = +-(a G1 + b G2) mod pE at every prime: ",
        [[(i-1)\p, (i-1)%p] | i <- [1..p^2], surv[i]], "   (", (getabstime() - t0)/1000., " s)");
}
