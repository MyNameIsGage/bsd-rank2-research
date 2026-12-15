\\ Verify:
\\ (1) Exact local splitting theorem at p=3: E(Q_3)[3] != 0 <=> j(E) = +/-1 (mod 9) <=> Delta_E = +/-1 (mod 9)
\\     across 2,000 random good ordinary anomalous curves AND all Exp 8 p=3 curves!
\\ (2) Test whether v_3(j^2 - 1) or v_3(Delta^2 - 1) predicts the second digit v_3(kappa) >= 2 (p=3 analogue of order10)!
\\ (3) Find a p=5 global 5-torsion witness with 5 nmid Tam and rank >= 1 via Tate normal form b = u/v!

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

test_p3_split_random() = {
  print("=== TEST 1: Local splitting j = +/-1 (mod 9) <=> Delta = +/-1 (mod 9) on 2,000 random p=3 anomalous curves ===");
  setrand(20261215);
  my(tot = 0, m3 = 0, m6 = 0, sp = 0, bad_j = 0, bad_D = 0, bad_sign = 0);
  while(tot < 2000,
    my(a1 = random(81), a2 = random(81), a3 = random(81), a4 = random(81), a6 = random(81));
    my(E = ellinit([a1, a2, a3, a4, a6]));
    if(#E == 0 || E.disc % 3 == 0, next);
    my(ap = ellap(E, 3));
    if(ap % 3 != 1, next);
    tot++;
    my(m = 4 - ap);
    if(m == 3, m3++, m6++);
    my(is_sp = has_local_p_torsion(E, 3));
    if(is_sp, sp++);
    my(j_ok = (valuation(E.j^2 - 1, 3) >= 2));
    my(D_ok = (valuation(E.disc^2 - 1, 3) >= 2));
    if(j_ok != is_sp, bad_j++);
    if(D_ok != is_sp, bad_D++);
    \\ Exact sign check: m=3 => j = +1 (mod 9), m=6 => j = -1 (mod 9)
    my(target = if(m == 3, 1, 8));
    if(is_sp && lift(Mod(E.j, 9)) != target, bad_sign++);
  );
  print("RANDOM_2000,tot=", tot, ",m3=", m3, ",m6=", m6, ",split=", sp,
        ",bad_j=", bad_j, ",bad_D=", bad_D, ",bad_sign=", bad_sign);
};

test_p3_second_digit() = {
  print("=== TEST 2: Does v_3(j^2 - 1) or v_3(Delta^2 - 1) predict v_3(chi) >= 2 on Exp 8 p=3 primary + r3 curves? ===");
  my(rows = readvec("verified_data/p3_s2_integrality/edge_cases_gp.txt"));
  my(n_split = 0, match_j3 = 0, match_D3 = 0, match_j_chi = 0, match_D_chi = 0);
  my(tot = 0, bad_D = 0);
  for(idx = 1, #rows,
    my(tag = rows[idx][1]);
    if(tag == "excl_tam3", next);
    my(lbl, N, rk, p, m, tam, tors, aa, B);
    [tag, lbl, N, rk, p, m, tam, tors, aa, B] = rows[idx];
    my(E = ellinit(aa), C = ellinit(aa, 3));
    tot++;
    my(is_sp = has_local_p_torsion(E, 3));
    my(D_ok = (valuation(E.disc^2 - 1, 3) >= 2));
    if(D_ok != is_sp, bad_D++);
    if(is_sp && tors % 3 != 0,
      n_split++;
      my(vj = valuation(E.j^2 - 1, 3), vD = valuation(E.disc^2 - 1, 3));
      my(s2 = ellpadics2(E, 3, 20), L = log(1 + 3 + O(3^20)));
      my(H = ellpadicheightmatrix(E, 3, 20, B), G = (H[1] - s2 * H[2]) / L);
      my(z = vector(rk, i, ellpadiclog(E, 3, 20, ellmul(E, B[i], m)) / m)~);
      my(vR = valuation(matdet(G), 3), vK = valuation(z~ * matadjoint(G) * z, 3));
      \\ Compute v_chi
      my(gd = ellglobalred(E), M = m / 3);
      for(i = 1, #gd[5], M = lcm(M, gd[5][i][4]));
      \\ Quick adapt
      my(pts = apply(P -> if(denominator(P[1])%3==0, [0], ellmul(C, Mod(P,3), m/3)), B));
      my(j0 = 0); for(i = 1, rk, if(pts[i] != [0], j0 = i; break));
      if(j0 > 0,
        my(S = matid(rk), T0 = pts[j0]);
        my(phi = vector(rk, i, if(pts[i]==[0], 0, elllog(C, pts[i], T0, 3))));
        S[,1] = matid(rk)[,j0]; S[,j0] = matid(rk)[,1];
        for(i = 2, rk, my(a = lift(Mod(phi * S[,i], 3))); S[,i] -= a * S[,1]);
        my(D = matid(rk)); D[1,1] = 3;
        my(A = D * S~ * G * S * D, w = D * S~ * z / 3);
        my(T = ellneg(C, if(denominator(B[j0][1])%3==0, [0], ellmul(C, Mod(B[j0],3), M))));
        my(s1 = (3*T[1]^2 + 2*C.a2*T[1] + C.a4 - C.a1*T[2]) / (2*T[2] + C.a1*T[1] + C.a3));
        my(c_ff = -(s1 - C.a1) / M);
        my(c = if(type(c_ff) == "t_FFELT", lift(polcoef(c_ff.pol, 0)), lift(c_ff)));
        my(chi = 2*w[1]/c - A[1,1]/c^2);
        my(vchi = valuation(chi, 3));
        if((vchi >= 2) == (vj >= 3), match_j_chi++);
        if((vchi >= 2) == (vD >= 3), match_D_chi++);
        if(n_split <= 15,
          print("SPLIT_D2,", lbl, ",m=", m, ",vR=", vR, ",vK=", vK, ",vchi=", vchi,
                ",v(j^2-1)=", vj, ",v(D^2-1)=", vD, ",v(c4^3-1)=", valuation(E.c4^3 - 1, 3),
                ",v(c6^2-1)=", valuation(E.c6^2 - 1, 3));
        );
      );
    );
  );
  print("TEST2_SUMMARY,tot=", tot, ",bad_D=", bad_D, ",n_split=", n_split,
        ",match_vchi_ge2_vs_vj_ge3=", match_j_chi, "/", n_split,
        ",match_vchi_ge2_vs_vD_ge3=", match_D_chi, "/", n_split);
};

test_p5_global_tors_tate() = {
  print("=== TEST 3: Search Tate 5-torsion family (b = u/v) for rank >= 1 with 5 nmid Tam ===");
  my(ok_cnt = 0, pass_cnt = 0, tam_fail = 0);
  for(u = -15, 15,
    if(u == 0, next);
    for(v = 1, 15,
      if(gcd(u, v) != 1, next);
      my(b = u / v);
      if(b == -1, next);
      \\ Clear denominators: y^2 + (v-u)xy - u*v^2*y = x^3 - u*v*x^2 (scaled by v)
      my(E0 = ellinit([v - u, -u*v, -u*v^2, 0, 0]));
      if(#E0 == 0, next);
      my(E = ellminimalmodel(E0), gd = ellglobalred(E));
      if(gd[1] % 5 == 0, next);
      my(ap = ellap(E, 5));
      if(ap % 5 == 0, next);
      my(tam = gd[3]);
      if(tam % 5 != 0,
        \\ Check if it has a rational point of infinite order via small search (or ellrank if N small)
        my(P = 0);
        if(gd[1] < 200000,
          my(rkinfo = ellrank(E));
          if(rkinfo[1] >= 1 && #rkinfo[4] >= 1, P = rkinfo[4][1]);
        ,
          for(x = -30, 30,
            my(ys = ellordinate(E, x));
            for(j = 1, #ys,
              if(ellorder(E, [x, ys[j]]) == 0, P = [x, ys[j]]; break(2));
            );
          );
        );
        if(P != 0,
          ok_cnt++;
          my(m = 6 - ap, L = log(1 + 5 + O(5^18)), s2 = ellpadics2(E, 5, 18));
          my(z = ellpadiclog(E, 5, 18, ellmul(E, P, m)) / m);
          my(H = ellpadicheight(E, [5, [1, -s2]], 18, P) / L);
          my(vz = valuation(z, 5), vH = valuation(H, 5), vK = 2*vz);
          if(vz >= 2 && vH >= 0 && vK >= 4, pass_cnt++);
          print("P5_GLOBAL_TORS_OK,b=", b, ",N=", gd[1], ",tam=", tam, ",ap=", ap,
                ",vz=", vz, ",vH=", vH, ",vK=", vK);
          if(ok_cnt >= 6, break(2));
        );
      );
    );
  );
  print("TEST3_P5_SUMMARY,ok_cnt=", ok_cnt, ",pass_cnt=", pass_cnt);
};

{
  test_p3_split_random();
  test_p3_second_digit();
  test_p5_global_tors_tate();
}
quit;
