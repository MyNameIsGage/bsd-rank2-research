\\ Clean-room PARI/GP verification of the p=3 Katz s2-integrality,
\\ Mazur-Tate sigma-integrality, Theorem C in s2-coordinates, First-Column Lemma,
\\ global p-torsion log-divisibility (lambda_E(P) in p^2 Z_p, v_p(kappa) >= 4),
\\ and edge-case analysis (3 rational 3-torsion curves, 15 rank-3 curves, m=3/m=6, 3|Tam).

check(ok, msg) = if(!ok, error(msg));
resmod(x, q) = lift(Mod(x, q));
ff2int(x) = if(type(x) == "t_FFELT", lift(polcoef(x.pol, 0)), lift(x));

\\ Build formal sigma_s(t) directly from the ODE -(d/dz)^2 log(sigma) = x(z) + s
build_sigma_series(E, s, Ndeg=22) = {
  my(a1=E.a1, a2=E.a2, a3=E.a3, a4=E.a4, a6=E.a6);
  my(T = 't + O('t^(Ndeg+2)), w = T^3);
  for(k = 1, Ndeg+2,
    w = T^3 + a1*T*w + a2*T^2*w + a3*w^2 + a4*T*w^2 + a6*w^3;
  );
  my(x = T / w, y = -1 / w);
  my(omega = deriv(x) / (2*y + a1*x + a3));
  my(z = intformal(omega));
  my(t_of_z = serreverse(z));
  my(x_z = subst(x, 't, t_of_z));
  my(f = -(x_z + s - 1/'t^2));
  my(g2 = intformal(intformal(f)));
  my(sig_t = subst('t * exp(g2), 't, z));
  [sig_t, z];
};

\\ Evaluate p-adic height H_s(W) directly from formal sigma_s(t) for W in Gamma_1
direct_height_Gamma1(E, W, sig_t, L, p, prec) = {
  my(xW = W[1], yW = W[2], tW = -xW / yW);
  check(valuation(tW, p) >= 1, "W not in E_1");
  my(dW = sqrtint(denominator(xW)));
  check(dW^2 == denominator(xW), "denom(xW) not square");
  my(tpad = tW + O(p^prec));
  my(sig_val = subst(truncate(sig_t), 't, tpad));
  (2 / L) * log((dW / sig_val) * (1 + O(p^prec)));
};

\\ Direct Gram matrix via formal sigma_s(t) (no ellpadicheight call!)
direct_gram_from_sigma(E, B, s, p, prec, Ndeg=20) = {
  my(gd = ellglobalred(E), ap = ellap(E, p), m = p + 1 - ap);
  my(n = m);
  for(i = 1, #gd[5], n = lcm(n, gd[5][i][4]));
  my(L = log(1 + p + O(p^prec)));
  my(sz = build_sigma_series(E, s, Ndeg), sig_t = sz[1]);
  my(r = #B, G = matrix(r, r), nB = vector(r, i, ellmul(E, B[i], n)));
  for(i = 1, r,
    G[i, i] = direct_height_Gamma1(E, nB[i], sig_t, L, p, prec) / n^2;
  );
  for(i = 1, r,
    for(j = i + 1, r,
      my(Wsum = elladd(E, nB[i], nB[j]));
      my(hsum = direct_height_Gamma1(E, Wsum, sig_t, L, p, prec) / n^2);
      G[i, j] = (hsum - G[i, i] - G[j, j]) / 2;
      G[j, i] = G[i, j];
    );
  );
  [G, sig_t, sz[2], n];
};

redpt(C, P, p, h) = if(denominator(P[1]) % p == 0, [0], ellmul(C, Mod(P, p), h));

adapt_basis(C, B, p, h) = {
  my(r = #B, pts = apply(P -> redpt(C, P, p, h), B), j = 0, S = matid(r), phi, T, a);
  for(i = 1, r, if(pts[i] != [0], j = i; break));
  if(!j, return([]));
  T = pts[j];
  phi = vector(r, i, if(pts[i] == [0], 0, elllog(C, pts[i], T, p)));
  S[, 1] = matid(r)[, j];
  S[, j] = matid(r)[, 1];
  for(i = 2, r,
    a = lift(Mod(phi * S[, i], p));
    if(2*a > p, a -= p);
    S[, i] -= a * S[, 1];
  );
  [S, phi, j];
};

\\ Flex slope s1(T) - a1 at order-3 point T over F_3
flex_beta_p3(C, T) = {
  my(x = T[1], y = T[2]);
  my(s1 = (3*x^2 + 2*C.a2*x + C.a4 - C.a1*y) / (2*y + C.a1*x + C.a3));
  s1 - C.a1;
};

has_local_p_torsion(E, p) = {
  my(f = elldivpol(E, p), rts = polrootspadic(f, p, 14), x, disc_y);
  for(i = 1, #rts,
    x = rts[i];
    disc_y = 4*(x^3 + E.a2*x^2 + E.a4*x + E.a6) + (E.a1*x + E.a3)^2;
    if(issquare(disc_y), return(1));
  );
  0;
};

\\ PART 1: Exhaustive 108 mod-3 good ordinary Weierstrass models
part1_exhaustive_mod3() = {
  print("=== PART 1: Exhaustive mod-3 good ordinary Weierstrass models ===");
  my(cnt = 0, anom_cnt = 0, bad_s2 = 0, bad_s2_mod3 = 0, bad_sig_can = 0, bad_sig_noncan = 0, bad_flex = 0);
  my(prec = 34, Ndeg = 20);
  for(a1 = 0, 2, for(a2 = 0, 2, for(a3 = 0, 2, for(a4 = 0, 2, for(a6 = 0, 2,
    my(E = ellinit([a1, a2, a3, a4, a6]));
    if(#E == 0 || E.disc % 3 == 0, next);
    my(ap = ellap(E, 3));
    if(ap % 3 == 0, next);
    cnt++;
    my(s2 = ellpadics2(E, 3, prec));
    if(valuation(s2, 3) < 0, bad_s2++);
    if(lift(Mod(s2, 3)) != lift(Mod(E.b4 / E.b2, 3)), bad_s2_mod3++);

    \\ Check canonical sigma(t)/t in Z_3[[t]] through t^18
    my(sz = build_sigma_series(E, s2, Ndeg), ratio = sz[1] / 't);
    for(k = 0, Ndeg - 2,
      if(valuation(polcoef(ratio, k), 3) < 0, bad_sig_can++; break);
    );
    \\ Check non-canonical s2 + 1 has exact pole v_3(c_4) = -1
    my(sz_nc = build_sigma_series(E, s2 + 1, 8), c4_nc = polcoef(sz_nc[1] / 't, 4));
    if(valuation(c4_nc, 3) != -1, bad_sig_noncan++);

    \\ If anomalous (a3 = 1 or -2, i.e. b2 = 1 mod 3), check flex identity (s1-a1)^2 = b2 = 1 mod 3
    if(ap % 3 == 1,
      anom_cnt++;
      my(C = ellinit([a1, a2, a3, a4, a6], 3), m = 4 - ap, h = m / 3);
      my(found = 0);
      for(x0 = 0, 2,
        my(pts = ellordinate(C, Mod(x0, 3)));
        for(j = 1, #pts,
          my(P = [Mod(x0, 3), pts[j]]);
          if(ellorder(C, P) == 3,
            found++;
            my(beta = flex_beta_p3(C, P));
            if(beta^2 != Mod(1, 3), bad_flex++);
          );
        );
      );
      check(found == 2, "Expected 2 points of order 3 over F_3");
    );
  )))));
  print("RESULT_PART1,good_ord=", cnt, ",anom=", anom_cnt,
        ",bad_s2=", bad_s2, ",bad_s2_mod3=", bad_s2_mod3,
        ",bad_sig_can=", bad_sig_can, ",bad_sig_noncan_c4=", bad_sig_noncan,
        ",bad_flex=", bad_flex);
};

\\ PART 2: All 15 rank-3 p=3 curves (direct ODE sigma vs PARI, s2-shift vs E2-shift, First-Column, log mod 27)
part2_rank3_p3(rows) = {
  print("=== PART 2: 15 Rank-3 p=3 curves (direct ODE sigma, s2 vs E2 shift, FC, mod-27 log) ===");
  my(n_ok = 0, n_e2_breaks_m2 = 0, n_naive_log_fails = 0, n_corr_log_ok = 0, n_fermat_ok = 0);
  my(prec = 26);
  for(idx = 1, #rows,
    if(rows[idx][1] != "r3_p3", next);
    my(tag, lbl, N, rk, p, m, tam, tors, aa, B);
    [tag, lbl, N, rk, p, m, tam, tors, aa, B] = rows[idx];
    my(E = ellinit(aa), gd = ellglobalred(E), C = ellinit(aa, p));
    my(s2 = ellpadics2(E, p, prec), L = log(1 + p + O(p^prec)));
    my(H = ellpadicheightmatrix(E, p, prec, B));
    my(G_pari = (H[1] - s2 * H[2]) / L);
    my(R_pari = matdet(G_pari));
    my(z = vector(rk, i, ellpadiclog(E, p, prec, ellmul(E, B[i], m)) / m)~);
    my(K = z~ * matadjoint(G_pari) * z);

    \\ Independent direct height matrix from formal ODE sigma_s2(t) (no ellpadicheight!)
    my(dg = direct_gram_from_sigma(E, B, s2, p, prec, 24));
    my(G_ode = dg[1], n_mult = dg[4]);
    my(v_diff_G = valuation(G_ode - G_pari, p));
    check(v_diff_G >= 12, Str("ODE sigma Gram mismatch on ", lbl, ": ", v_diff_G));

    \\ Check s2-shift (delta_s = 1, 3) vs E2-shift (delta_e = 1 => delta_s = -1/12)
    my(R_s1 = matdet((H[1] - (s2 + 1) * H[2]) / L));
    my(R_s3 = matdet((H[1] - (s2 + 3) * H[2]) / L));
    my(R_e1 = matdet((H[1] - (s2 - 1/12) * H[2]) / L));
    my(vR = valuation(R_pari, p), vK = valuation(K, p));
    my(v_dR_s1 = valuation(R_s1 - R_pari, p));
    my(v_dR_s3 = valuation(R_s3 - R_pari, p));
    my(v_dR_e1 = valuation(R_e1 - R_pari, p));
    check(v_dR_s1 == vK - 1, "s2 shift delta=1 val mismatch");
    check(v_dR_s3 == vK, "s2 shift delta=3 val mismatch");
    check(v_dR_e1 == vK - 2, "E2 shift delta=1 val mismatch");
    \\ Does E2 unit shift break the 3^-2 digit?
    if(v_dR_e1 == -2, n_e2_breaks_m2++);

    \\ Check adapted basis, First-Column Lemma with flex slope, and mod-3 Fermat quotient
    my(ab = adapt_basis(C, B, p, m / p), S = ab[1], D = matid(rk));
    D[1, 1] = p;
    my(M = m / p);
    for(i = 1, #gd[5], M = lcm(M, gd[5][i][4]));
    my(T = ellneg(C, redpt(C, B[ab[3]], p, M)));
    my(beta = flex_beta_p3(C, T));
    my(c_flex = ff2int(-beta / M));
    my(A = D * S~ * G_pari * S * D, w = D * S~ * z / p);
    my(v_fc = valuation(A[, 1] - c_flex * w, p));
    check(v_fc >= 1, Str("FC failed on ", lbl));

    \\ Check mod-3 Fermat quotient H(W) = -(a_W^2 - 1)/3 mod 3 and mod-27 log truncation on W = n_mult * B[1]
    my(W = ellmul(E, B[1], n_mult), tW = -W[1]/W[2], aW = numerator(W[1]));
    my(hW = G_pari[1, 1] * n_mult^2);
    my(fq = -(aW^2 - 1) / 3);
    if(valuation(hW - fq, 3) >= 1, n_fermat_ok++);
    my(logW = ellpadiclog(E, 3, prec, W));
    my(naive_log = tW + (E.a1 / 2) * tW^2);
    my(corr_log = tW + (E.a1 / 2) * tW^2 + ((E.a1^2 + E.a2) / 3) * tW^3);
    my(v_naive = valuation(logW - naive_log, 3), v_corr = valuation(logW - corr_log, 3));
    if(valuation(tW, 3) == 1 && v_naive == 2, n_naive_log_fails++);
    if(v_corr >= 3, n_corr_log_ok++);

    n_ok++;
    print("R3,", lbl, ",vR=", vR, ",vK=", vK, ",v_s2=", valuation(s2, 3),
          ",v_diff_ODE=", v_diff_G, ",v_dR_s1=", v_dR_s1, ",v_dR_s3=", v_dR_s3,
          ",v_dR_e1=", v_dR_e1, ",c_flex=", c_flex, ",v_fc=", v_fc,
          ",vtW=", valuation(tW, 3), ",v_naive_log=", v_naive, ",v_corr_log=", v_corr);
  );
  print("SUMMARY_PART2,n_ok=", n_ok, ",e2_unit_breaks_3m2=", n_e2_breaks_m2,
        ",fermat_ok=", n_fermat_ok, ",naive_log_fails_at_vt1=", n_naive_log_fails,
        ",corr_log_mod27_ok=", n_corr_log_ok);
};

\\ PART 3: All 3 rational 3-torsion rank-2 curves (all 9 lifts + global torsion theorem + Miller identity)
part3_rational_3torsion(rows) = {
  print("=== PART 3: 3 Rational 3-torsion curves (all 9 lifts & global lambda_E in 9 Z_3 theorem) ===");
  my(prec = 26);
  for(idx = 1, #rows,
    if(rows[idx][1] != "tors3", next);
    my(tag, lbl, N, rk, p, m, tam, tors, aa, B);
    [tag, lbl, N, rk, p, m, tam, tors, aa, B] = rows[idx];
    my(E = ellinit(aa), gd = ellglobalred(E), C = ellinit(aa, p));
    my(Tinfo = elltors(E));
    check(Tinfo[1] % 3 == 0, "expected 3-torsion");
    my(T3 = ellmul(E, Tinfo[3][1], Tinfo[2][1] / 3));
    check(ellorder(E, T3) == 3, "T3 order != 3");

    my(s2 = ellpadics2(E, p, prec), L = log(1 + p + O(p^prec)));
    my(H = ellpadicheightmatrix(E, p, prec, B));
    my(G = (H[1] - s2 * H[2]) / L);
    my(z = vector(rk, i, ellpadiclog(E, p, prec, ellmul(E, B[i], m)) / m)~);
    my(vR = valuation(matdet(G), p), vK = valuation(z~ * matadjoint(G) * z, p));
    my(vG = valuation(G, p), vz = [valuation(z[1], p), valuation(z[2], p)]);

    \\ Direct ODE sigma check on torsion-free lift
    my(dg = direct_gram_from_sigma(E, B, s2, p, prec, 22));
    my(v_diff_G = valuation(dg[1] - G, p));
    check(v_diff_G >= 12, "ODE mismatch on tors3");

    \\ Enumerate all 9 lifts (P1 + a*T3, P2 + b*T3)
    my(cnt_i0 = 0, cnt_i1 = 0, fc_ok = 0);
    my(M = m / p);
    for(i = 1, #gd[5], M = lcm(M, gd[5][i][4]));
    for(a = 0, 2, for(b = 0, 2,
      my(Blift = [elladd(E, B[1], ellmul(E, T3, a)), elladd(E, B[2], ellmul(E, T3, b))]);
      my(ab = adapt_basis(C, Blift, p, m / p));
      if(#ab == 0,
        cnt_i0++;
      ,
        cnt_i1++;
        my(S = ab[1], D = matdiagonal([p, 1]));
        my(A = D * S~ * G * S * D, w = D * S~ * z / p);
        my(T = ellneg(C, redpt(C, Blift[ab[3]], p, M)));
        my(c_flex = ff2int(-flex_beta_p3(C, T) / M));
        check(valuation(A[, 1], p) >= 1 && valuation(w, p) >= 1, "expected A[,1]=w=0 mod 3 on tors3!");
        if(valuation(A[, 1] - c_flex * w, p) >= 1, fc_ok++);
      );
    ));

    \\ Direct verification of the global-torsion Miller identity h(-V)/h(V) = +/- (d_{U+V}/d_{U-V})^{-3}
    my(U = ellmul(E, T3, M));
    my(V = ellmul(E, B[1], m * M)); \\ in Gamma_1
    my(xT = ellneg(E, U)[1], yT = ellneg(E, U)[2]);
    my(lamT = (3*xT^2 + 2*E.a2*xT + E.a4 - E.a1*yT) / (2*yT + E.a1*xT + E.a3));
    my(FV = V[2] - yT - lamT * (V[1] - xT));
    my(negV = ellneg(E, V));
    my(FnegV = negV[2] - yT - lamT * (negV[1] - xT));
    my(dUpV = sqrtint(denominator(elladd(E, U, V)[1])));
    my(dUmV = sqrtint(denominator(elladd(E, U, negV)[1])));
    my(rat_check = abs((FnegV / FV) * (dUpV / dUmV)^3));
    check(rat_check == 1, Str("Global Miller identity failed on ", lbl, ": ", rat_check));

    print("TORS3,", lbl, ",vG=", vG, ",vR=", vR, ",vz=", vz, ",vK=", vK,
          ",v_diff_ODE=", v_diff_G, ",lifts_i0=", cnt_i0, ",lifts_i1=", cnt_i1,
          ",fc_ok=", fc_ok, ",miller_exact_1=", (rat_check == 1));
  );
};

\\ PART 4: m=3 sample + notable curves + 3|Tam negative controls
part4_m3_and_tam(rows) = {
  print("=== PART 4: m=3 curves, notable curves, and 3|Tam negative controls ===");
  my(prec = 22);
  for(idx = 1, #rows,
    my(tag = rows[idx][1]);
    if(tag != "m3_p3" && tag != "notable" && tag != "excl_tam3", next);
    my(lbl, N, rk, p, m, tam, tors, aa, B);
    [tag, lbl, N, rk, p, m, tam, tors, aa, B] = rows[idx];
    my(E = ellinit(aa), gd = ellglobalred(E), C = ellinit(aa, p));
    my(s2 = ellpadics2(E, p, prec), L = log(1 + p + O(p^prec)));
    my(H = ellpadicheightmatrix(E, p, prec, B));
    my(G = (H[1] - s2 * H[2]) / L);
    my(R = matdet(G));
    my(z = vector(rk, i, ellpadiclog(E, p, prec, ellmul(E, B[i], m)) / m)~);
    my(K = z~ * matadjoint(G) * z);
    my(loc_tor = has_local_p_torsion(E, p));
    my(vR = valuation(R, p), vK = valuation(K, p), vG = valuation(G, p), vs2 = valuation(s2, p));
    my(crit = ((vK >= 1) == (vR >= -1 || loc_tor == 1)));
    my(v_fc = -99);
    if(tag != "excl_tam3",
      my(ab = adapt_basis(C, B, p, m / p));
      if(#ab > 0,
        my(S = ab[1], D = matid(rk)); D[1, 1] = p;
        my(M = m / p); for(i = 1, #gd[5], M = lcm(M, gd[5][i][4]));
        my(T = ellneg(C, redpt(C, B[ab[3]], p, M)));
        my(c_flex = ff2int(-flex_beta_p3(C, T) / M));
        my(A = D * S~ * G * S * D, w = D * S~ * z / p);
        v_fc = valuation(A[, 1] - c_flex * w, p);
      );
    );
    print(tag, ",", lbl, ",rk=", rk, ",m=", m, ",tam=", tam, ",tors=", tors,
          ",vs2=", vs2, ",vG=", vG, ",vR=", vR, ",vK=", vK, ",tor=", loc_tor,
          ",crit=", crit, ",v_fc=", v_fc);
  );
};

{
  part1_exhaustive_mod3();
  my(rows = readvec("verified_data/p3_s2_integrality/edge_cases_gp.txt"));
  part2_rank3_p3(rows);
  part3_rational_3torsion(rows);
  part4_m3_and_tam(rows);
}
quit;
