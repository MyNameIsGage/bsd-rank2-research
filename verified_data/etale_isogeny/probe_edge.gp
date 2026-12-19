
check(ok, msg) = if(!ok, error(msg));

has_local_p_torsion(E, p) = {
  my(f = elldivpol(E, p), rts = polrootspadic(f, p, 14), x, disc_y);
  for(i = 1, #rts,
    x = rts[i];
    disc_y = 4*(x^3 + E.a2*x^2 + E.a4*x + E.a6) + (E.a1*x + E.a3)^2;
    if(issquare(disc_y), return(1));
  );
  0;
};

redpt(C, P, p, h) = if(P == [0] || denominator(P[1]) % p == 0, [0], ellmul(C, Mod(P, p), h));

compute_iota_gen(C, B, p, h) = {
  for(i = 1, #B, if(redpt(C, B[i], p, h) != [0], return(1)));
  0;
};

compute_iota_full(E, C, B, p, h) = {
  if(compute_iota_gen(C, B, p, h) == 1, return(1));
  if(elltors(E)[1] % p == 0, return(1));
  0;
};

express_in_basis(Ep, Bp, Q) = {
  my(r = #Bp, M = ellheightmatrix(Ep, Bp));
  my(v = vector(r, i, ellheight(Ep, Bp[i], Q))~);
  my(c_real = matsolve(M, v));
  my(c = vector(r, i, round(c_real[i])));
  my(R = [0]);
  for(i = 1, r, R = elladd(Ep, R, ellmul(Ep, Bp[i], c[i])));
  my(diff = ellsub(Ep, Q, R));
  check(ellorder(Ep, diff) > 0, "express_in_basis failed");
  [c, ellorder(Ep, diff)];
};

kernel_d_inf(E, f, p) = {
  my(rts = polrootsreal(f));
  for(i = 1, #rts,
    my(xr = rts[i]);
    my(dy = 4*(xr^3 + E.a2*xr^2 + E.a4*xr + E.a6) + (E.a1*xr + E.a3)^2);
    if(dy >= -1e-20, return(p));
  );
  1;
};

kernel_is_rational(E, f) = {
  my(fac = factor(f));
  for(i = 1, matsize(fac)[1],
    if(poldegree(fac[i, 1]) == 1,
      my(xq = -polcoef(fac[i, 1], 0) / polcoef(fac[i, 1], 1));
      my(dy = 4*(xq^3 + E.a2*xq^2 + E.a4*xq + E.a6) + (E.a1*xq + E.a3)^2);
      if(issquare(dy), return(1));
    );
  );
  0;
};

\\ Test directly whether Q in E'(Q) lies in phi(E(Q_p)) by solving x_phi(x) = x(Q) over Q_p!
\\ phi_v = [num_x(x), num_y(x,y), den(x)] where x_v = num_x(x)/den(x)^2, and x_v = u^2 * x_Q + r_shift.
pt_in_local_phi_image(Ei, phi_v, ur, Q, p) = {
  if(Q == [0], return(1));
  my(u = ur[1], r_shift = ur[2]);
  my(xv = u^2 * Q[1] + r_shift);
  my(numx = phi_v[1], den = phi_v[3]);
  \\ Solve numx(x) - xv * den(x)^2 == 0 in Q_p (make integral first!)
  my(poly = numx - xv * den^2);
  my(cd = denominator(content(poly)));
  poly = poly * cd;
  if(poldegree(poly) <= 0, return(0));
  my(rts = polrootspadic(poly, p, 14));
  for(i = 1, #rts,
    my(xp = rts[i]);
    my(dy = 4*(xp^3 + Ei.a2*xp^2 + Ei.a4*xp + Ei.a6) + (Ei.a1*xp + Ei.a3)^2);
    if(issquare(dy), return(1));
  );
  0;
};

eval_item(tag, cls, members, p, n, check_local_im) = {
  my(nM = #members, rk = #members[1][6]);
  my(E0 = ellinit(members[1][2]));
  my(M0 = ellisomat(E0, p, 1));
  if(#M0[1] <= 1, return(0));
  my(ap = ellap(E0, p), anom = if(ap % p == 1, 1, 0));

  my(data = vector(nM));
  for(i = 1, nM,
    my(lbl, aa, tors, tam, sha_an, B);
    [lbl, aa, tors, tam, sha_an, B] = members[i];
    my(E = ellinit(aa), C = ellinit(aa, p));
    my(m = ellcard(C), h = if(anom, m/p, m));
    my(L = log(1 + p + O(p^n)));
    my(H = ellpadicheightmatrix(E, p, n, B), s2 = ellpadics2(E, p, n));
    my(z = vector(rk, t, ellpadiclog(E, p, n, ellmul(E, B[t], m)) / m)~);
    my(G = (H[1] - s2 * H[2]) / L);
    my(R = matdet(G), K = z~ * matadjoint(G) * z);
    my(lt = has_local_p_torsion(E, p));
    my(ig = if(anom, compute_iota_gen(C, B, p, h), 0));
    my(ifull = if(anom, compute_iota_full(E, C, B, p, h), 0));
    data[i] = [E, C, B, m, s2, z, G, R, K, lt, ig, ifull, tors, tam, sha_an, lbl,
               valuation(G, p), valuation(R, p), valuation(K, p)];
  );

  for(i = 1, nM,
    my(Di = data[i], Ei = Di[1], Bi = Di[3], mi = Di[4]);
    my(M = ellisomat(Ei, p));
    for(k = 1, #M[1],
      if(M[2][1, k] != p, next);
      my(Ek_raw = ellinit(M[1][k][1]), f = M[1][k][2][3]);
      my(j = 0);
      for(t = 1, nM, if(ellisisom(Ek_raw, data[t][1]) != 0, j = t; break));
      if(j == 0, next);
      my(Dj = data[j], Ej = Dj[1], Bj = Dj[3]);
      my([Ev_a, phi_v] = ellisogeny(Ei, f));
      my(Ev = ellinit(Ev_a), ur = ellisisom(Ev, Ej));
      my(u = ur[1], r_shift = ur[2]);
      my(degf = poldegree(f));
      my(sigx = -2 * polcoef(f, degf - 1) / pollead(f));
      my(vu = valuation(u, p));
      my(kind = if(vu == 0, "etale", "connected"));
      my(rat_ker = kernel_is_rational(Ei, f));
      my(d_inf = kernel_d_inf(Ei, f, p));

      my(s2_pred = (p / u^2) * Di[5] + (sigx + r_shift) / u^2);
      my(v_s2_err = valuation(Dj[5] - s2_pred, p));

      my(Mphi = matrix(rk, rk), min_log_err = 999);
      for(c = 1, rk,
        my(Q = ellchangepoint(ellisogenyapply(phi_v, Bi[c]), ur));
        my([coords, tord] = express_in_basis(Ej, Bj, Q));
        for(row = 1, rk, Mphi[row, c] = coords[row]);
        my(zQ = ellpadiclog(Ej, p, n, ellmul(Ej, Q, mi)) / mi);
        my(zP = Di[6][c]);
        my(lerr = valuation(zQ - u * zP, p) - valuation(u * zP, p));
        min_log_err = min(min_log_err, lerr);
      );
      my(I_phi = abs(matdet(Mphi)), a_idx = valuation(I_phi, p));
      check(I_phi == p^a_idx, "index not p-power");

      my(G_diff = Mphi~ * Dj[7] * Mphi - p * Di[7]);
      my(v_G_err = valuation(G_diff, p) - valuation(p * Di[7], p));
      my(R_pred = p^(rk - 2*a_idx) * Di[8]);
      my(K_pred = u^2 * p^(rk - 1 - 2*a_idx) * Di[9]);
      my(v_R_err = valuation(Dj[8] - R_pred, p) - valuation(R_pred, p));
      my(v_K_err = valuation(Dj[9] - K_pred, p) - valuation(K_pred, p));

      \\ Probe E: check Q in L_1(E') <=> Q in phi(E(Q_p)) on every generator Q of E' (for anom etale!)
      my(loc_im_ok = -1);
      if(check_local_im && anom == 1 && vu == 0,
        loc_im_ok = 1;
        my(hj = Dj[4] / p);
        for(c = 1, rk,
          my(in_L1 = if(redpt(Dj[2], Bj[c], p, hj) == [0], 1, 0));
          my(in_phiQp = pt_in_local_phi_image(Ei, phi_v, ur, Bj[c], p));
          if(in_L1 != in_phiQp, loc_im_ok = 0);
        );
      );

      printf("E,%s,%s,%s,%s,%d,%d,%d,%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
        tag, cls, Di[16], Dj[16], p, rk, anom, kind, vu, rat_ker, d_inf, a_idx,
        Di[13], Dj[13], Di[14], Dj[14], Di[15], Dj[15],
        Di[11], Dj[11], Di[12], Dj[12], Di[10], Dj[10],
        Di[17], Dj[17], Di[18], Dj[18], Di[19], Dj[19],
        min(v_s2_err, min_log_err), min(v_G_err, min(v_R_err, v_K_err)),
        loc_im_ok);
    );
  );
  1;
};

{
  my(items = readvec("probe_edge_gp.txt"));
  print("HDR,tag,cls,src,dst,p,r,anom,kind,vu,rat_ker,d_inf,a,tors_s,tors_d,tam_s,tam_d,sha_s,sha_d,ig_s,ig_d,if_s,if_d,lt_s,lt_d,vG_s,vG_d,vR_s,vR_d,vK_s,vK_d,err_sl,err_GRK,loc_im_ok");
  for(i = 1, #items,
    my(tag = items[i][1], cls = items[i][2], ps = items[i][3], members = items[i][4]);
    for(j = 1, #ps,
      eval_item(tag, cls, members, ps[j], 22, 1);
    );
  );
  print("DONE");
}
quit;
