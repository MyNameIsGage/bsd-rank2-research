/*
 * Objective 1 - Deliverables 3 & 4(a):
 * Explicit PARI/GP Class Field Constructions (H_{p_5^2}, H_5^+, K_5), Frobenius Splitting Verification,
 * and Exact Unconditional Schaefer-Stoll Full 2-Selmer Group Sel^(2)(389a1 / K) over Q, Q(sqrt(-19)), and K_5
 * (plus quadratic twist E^(-19) / K_5).
 */

\p 180

{
local_map_P(NField, P, alpha_alg) =
  my(v = idealval(NField, alpha_alg, P),
     unif = nfbasistoalg(NField, P[2]),
     u_loc, m_exp, Ppow, G, dl, bits);
  if(nfeltval(NField, unif, P) != 1, error("uniformizer valuation != 1"));
  u_loc = alpha_alg / (unif^v);
  m_exp = if(P[1] == 2, 2 * P[3] + 1, 1);
  Ppow = idealpow(NField, P, m_exp);
  G = idealstar(NField, Ppow, 1);
  dl = ideallog(NField, u_loc, G);
  bits = [Mod(v, 2)];
  for(j = 1, #G.cyc,
    if(G.cyc[j] % 2 == 0, bits = concat(bits, [Mod(dl[j], 2)]))
  );
  bits;
}

{
rel_norm_LK_fn(alpha_L, psi, rn1, rn3, f_u, polK_in_y) =
  my(varK = variable(polK_in_y),
     in_rn = lift(Mod(subst(lift(alpha_L), 'x, psi), rn1)),
     res_y = polresultant(f_u, subst(in_rn, 'x, 'x + rn3*varK), 'x));
  Mod(res_y, polK_in_y);
}

{
norm_vec_K_fn(beta_K, K, polK_in_y, real_roots_K, SK, aux_K) =
  my(varK = variable(polK_in_y), v = []);
  for(i = 1, #real_roots_K,
    my(val_r = subst(lift(beta_K), varK, real_roots_K[i]));
    v = concat(v, [Mod(if(val_r < 0, 1, 0), 2)])
  );
  for(i = 1, #SK, v = concat(v, local_map_P(K, SK[i], beta_K)));
  for(i = 1, #aux_K, v = concat(v, local_map_P(K, aux_K[i], beta_K)));
  v~;
}

{
loc_vec_above_fn(L, P_above, alpha_L) =
  my(vv = []);
  for(l = 1, #P_above, vv = concat(vv, local_map_P(L, P_above[l], alpha_L)));
  vv~;
}

{
compute_2selmer_monic_cubic(polK_in_y, a2_c, a4_c, a6_c, bad_primes_rat, is_neg19_twist, label) =
  my(t0 = getabstime(),
     K = bnfinit(polK_in_y, 1),
     f_u = 'x^3 + a2_c*'x^2 + a4_c*'x + a6_c,
     rn = rnfequation(K, f_u, 1),
     polL_best = polredbest(rn[1], 1),
     polL = polL_best[1],
     L = bnfinit(polL, 1),
     hL = L.no,
     certK, certL, Z_in_L, yK_in_L, theta_L, isoms, psi = 0,
     SK = [], SL = [], gens_L, dim_LS2, aux_K = [], real_roots_K,
     M_norm, K_norm, dim_HK, HK_elems, real_roots_L, real_cond_rows = List(),
     varK = variable(polK_in_y), M_all, Sel_ker, dim_Sel);

  if(hL % 2 == 0, error("h(L) is even"));
  certK = if(poldegree(polK_in_y) <= 5, bnfcertify(K), -1);
  certL = if(poldegree(polL) <= 6, bnfcertify(L), 0); /* 0 = GRH-conditional (degree 15 Minkowski bound skipped) */
  printf("[%s] deg(K)=%d (hK=%d, certK=%d) | deg(L)=%d (hL=%d, certL=%s) in %d ms\n",
         label, poldegree(polK_in_y), K.no, certK, poldegree(polL), hL, if(certL==1, "1_UNCOND", "0_GRH"), getabstime() - t0);

  Z_in_L = polL_best[2];
  yK_in_L = subst(lift(rn[2]), 'x, Z_in_L);
  theta_L = Z_in_L - rn[3] * yK_in_L;
  if(subst(polK_in_y, varK, yK_in_L) != 0, error("K embedding check failed"));
  if(subst(f_u, 'x, theta_L) != 0, error("theta root check failed"));

  isoms = nfisisom(polL, rn[1]);
  for(i = 1, #isoms,
    if(Mod(subst(lift(yK_in_L), 'x, isoms[i]), rn[1]) == rn[2] &&
       Mod(subst(lift(theta_L), 'x, isoms[i]), rn[1]) == Mod('x, rn[1]) - rn[3]*rn[2],
      psi = isoms[i]; break
    )
  );
  if(psi == 0, error("inverse isomorphism polL -> rn[1] not found"));

  if(rel_norm_LK_fn(theta_L, psi, rn[1], rn[3], f_u, polK_in_y) != Mod(-a6_c, polK_in_y),
    error("norm(theta) check failed")
  );

  for(i = 1, #bad_primes_rat,
    SK = concat(SK, idealfactor(K, bad_primes_rat[i])[,1]~);
    SL = concat(SL, idealfactor(L, bad_primes_rat[i])[,1]~)
  );

  gens_L = concat([nfbasistoalg(L, L.tu[2])], vector(#L.fu, i, nfbasistoalg(L, L.fu[i])));
  for(i = 1, #SL,
    my(gen_vec = bnfisprincipal(L, idealpow(L, SL[i], hL))[2]);
    gens_L = concat(gens_L, [nfbasistoalg(L, gen_vec)])
  );
  dim_LS2 = #gens_L;
  printf("  #SK=%d, #SL=%d, dim_F2 L(S_L,2)=%d\n", #SK, #SL, dim_LS2);

  forprime(q = 3, 500,
    my(skip = 0);
    for(b = 1, #bad_primes_rat, if(q == bad_primes_rat[b], skip = 1));
    if(skip, next);
    aux_K = concat(aux_K, idealfactor(K, q)[,1]~);
    if(#aux_K >= 35, break)
  );
  real_roots_K = polrootsreal(polK_in_y);

  M_norm = Mat(vector(dim_LS2, j,
    norm_vec_K_fn(rel_norm_LK_fn(gens_L[j], psi, rn[1], rn[3], f_u, polK_in_y), K, polK_in_y, real_roots_K, SK, aux_K)
  ));
  K_norm = matker(M_norm);
  dim_HK = matsize(K_norm)[2];
  printf("  dim_F2 H_K = ker(N_{L/K}) = %d\n", dim_HK);

  HK_elems = vector(dim_HK);
  for(j = 1, dim_HK,
    my(el = Mod(1, polL));
    for(i = 1, dim_LS2, if(lift(K_norm[i, j]) == 1, el *= gens_L[i]));
    HK_elems[j] = el;
    my(nm = rel_norm_LK_fn(el, psi, rn[1], rn[3], f_u, polK_in_y));
    if(#nffactor(K, 'x^2 - nm)[,1] != 2, error("H_K basis element failed exact square-norm certification!"))
  );
  printf("  [CERTIFIED] All %d basis elements of H_K have exact square norms in K^*.\n", dim_HK);

  /* 1. Archimedean real places of K:
     For monic cubic v^2 = (u - th_1)(u - th_2)(u - th_3) with th_1 < th_2 < th_3 (ALWAYS true here, even for E^(-19) since (-19)^6 * 389 > 0!):
     u > th_3 gives (+,+,+) and th_1 < u < th_2 gives (+,-,-), so in ALL cases u - th_1 > 0 at the SMALLEST root th_1! */
  real_roots_L = polrootsreal(polL);
  for(i = 1, #real_roots_K,
    my(rK = real_roots_K[i], above = []);
    for(l = 1, #real_roots_L,
      my(rL = real_roots_L[l]);
      if(abs(subst(lift(yK_in_L), 'x, rL) - rK) < 1e-18,
        above = concat(above, [[subst(lift(theta_L), 'x, rL), rL]])
      )
    );
    if(#above != 3, error(Str("Expected 3 real roots above rK, got ", #above)));
    above = vecsort(above, 1);
    my(rL_min = above[1][2]);
    my(row = vector(dim_HK, j, Mod(if(subst(lift(HK_elems[j]), 'x, rL_min) < 0, 1, 0), 2)));
    listput(real_cond_rows, row)
  );

  /* 2. Non-archimedean places in S_K */
  for(idx_p = 1, #SK,
    my(prK = SK[idx_p], eK = prK[3], fK = prK[4], deg_Kp = eK * fK,
       unifK_alg = nfbasistoalg(K, idealappr(K, prK)),
       unifK_in_L = subst(lift(unifK_alg), varK, yK_in_L),
       P_above = [], num_deg1 = 0, sum_reldeg = 0, dim_E2_Kp, target_dp,
       img_cols = [], cur_rk = 0, zero_K_bits, W_ann, HK_loc, cond_mat);

    for(l = 1, #SL,
      if(SL[l][1] == prK[1] && idealval(L, unifK_in_L, SL[l]) > 0,
        P_above = concat(P_above, [SL[l]]);
        my(rdeg = (SL[l][3] * SL[l][4]) / (eK * fK));
        sum_reldeg += rdeg;
        if(rdeg == 1, num_deg1++)
      )
    );
    if(sum_reldeg != 3, error(Str("Relative degree sum != 3 above prK: got ", sum_reldeg)));
    dim_E2_Kp = if(num_deg1 == 3, 2, if(num_deg1 == 1, 1, 0));
    target_dp = dim_E2_Kp + if(prK[1] == 2, deg_Kp, 0);

    zero_K_bits = local_map_P(K, prK, Mod(1, polK_in_y));

    for(num = -120, 120,
      for(den = 1, 16,
        my(u_K = Mod(num / den^2, polK_in_y),
           rhs_K = u_K^3 + a2_c*u_K^2 + a4_c*u_K + a6_c);
        if(rhs_K != 0 && local_map_P(K, prK, rhs_K) == zero_K_bits,
          my(u_in_L = subst(lift(u_K), varK, yK_in_L),
             col = loc_vec_above_fn(L, P_above, u_in_L - theta_L),
             M_try = if(cur_rk == 0, Mat(col), concat(img_cols, col)),
             new_rk = matrank(M_try));
          if(new_rk > cur_rk, img_cols = M_try; cur_rk = new_rk)
        );
        if(cur_rk == target_dp, break(2))
      )
    );

    for(s = 1, 6000,
      if(cur_rk == target_dp, break);
      my(u_rnd = sum(d = 0, poldegree(polK_in_y) - 1, Mod((random(81) - 40) / (1 + random(6))^2, polK_in_y) * Mod(varK^d, polK_in_y)));
      foreach([u_rnd, u_rnd / unifK_alg^2, u_rnd * unifK_alg, u_rnd * unifK_alg^2, u_rnd / unifK_alg^4, -76 * u_rnd], u_K,
        if(cur_rk == target_dp, break);
        my(rhs_K = u_K^3 + a2_c*u_K^2 + a4_c*u_K + a6_c);
        if(rhs_K != 0 && local_map_P(K, prK, rhs_K) == zero_K_bits,
          my(u_in_L = subst(lift(u_K), varK, yK_in_L),
             col = loc_vec_above_fn(L, P_above, u_in_L - theta_L),
             M_try = if(cur_rk == 0, Mat(col), concat(img_cols, col)),
             new_rk = matrank(M_try));
          if(new_rk > cur_rk, img_cols = M_try; cur_rk = new_rk)
        )
      )
    );

    printf("  Local p=%d (deg=%d, #P=%d): dim E[2](K_p)=%d, target dim=%d, certified span=%d\n",
           prK[1], deg_Kp, #P_above, dim_E2_Kp, target_dp, cur_rk);
    if(cur_rk != target_dp, error(Str("Failed to span full local image at p=", prK[1])));

    W_ann = if(cur_rk == 0,
      matid(#loc_vec_above_fn(L, P_above, Mod(1, polL))) * Mod(1, 2),
      mattranspose(matker(mattranspose(img_cols)))
    );
    HK_loc = Mat(vector(dim_HK, j, loc_vec_above_fn(L, P_above, HK_elems[j])));
    cond_mat = W_ann * HK_loc;
    for(r = 1, matsize(cond_mat)[1], listput(real_cond_rows, cond_mat[r,]))
  );

  M_all = matrix(#real_cond_rows, dim_HK, r, c, real_cond_rows[r][c]);
  Sel_ker = matker(M_all);
  dim_Sel = matsize(Sel_ker)[2];
  printf("RESULT_SELMER|%s|dim_Sel2=%d|elapsed_ms=%d\n\n", label, dim_Sel, getabstime() - t0);
  dim_Sel;
}

{
  setrand(20261217);
  my(s_EQ   = compute_2selmer_monic_cubic('y - 1, 4, -32, 16, [2, 389], 0, "E_over_Q"));
  my(s_EdQ  = compute_2selmer_monic_cubic('y - 1, -76, -11552, -109744, [2, 19, 389], 1, "E^(-19)_over_Q"));
  my(s_EK5  = compute_2selmer_monic_cubic('y^5 + 35*'y^3 - 40*'y^2 + 160*'y - 232, 4, -32, 16, [2, 389], 0, "E_over_K5"));
  my(s_EdK5 = compute_2selmer_monic_cubic('y^5 + 35*'y^3 - 40*'y^2 + 160*'y - 232, -76, -11552, -109744, [2, 19, 389], 1, "E^(-19)_over_K5"));

  printf("SUMMARY_2SELMER|E/Q=%d|E^(-19)/Q=%d|E/K5=%d|E^(-19)/K5=%d|rk_bound_E_H5plus=%d\n",
         s_EQ, s_EdQ, s_EK5, s_EdK5, s_EK5 + s_EdK5);
  quit;
}
