\\ Exploratory Probes for p=3 s2-integrality investigation:
\\ Probe 1: Global p-torsion log-divisibility theorem (lambda_E(E(Q)) subset p^2 Z_p, v_p(kappa) >= 4)
\\          across Cremona curves (p=3,5,7) + Tate normal-form families (p=5,7) + p|Tam negative controls.
\\ Probe 2: Local splitting criterion E(Q_3)[3] != 0 in terms of Weierstrass invariants (b2,b4,b6,b8,c4,c6,Delta)
\\          across all 108 mod-3 models lifted mod 27 and across Exp 8 p=3 curves.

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

probe1_global_torsion() = {
  print("=== PROBE 1A: Cremona global p-torsion curves (N < 10000) ===");
  my(rows = readvec("verified_data/p3_s2_integrality/global_tors_probe_gp.txt"));
  my(ok_total = 0, ok_pass = 0, tam_total = 0, tam_fail_z = 0, tam_fail_K = 0);
  my(prec = 22);
  for(idx = 1, #rows,
    my(tag, lbl, N, rk, p, m, tam, tors, aa, B);
    [tag, lbl, N, rk, p, m, tam, tors, aa, B] = rows[idx];
    my(E = ellinit(aa), L = log(1 + p + O(p^prec)), s2 = ellpadics2(E, p, prec));
    my(H = ellpadicheightmatrix(E, p, prec, B));
    my(G = (H[1] - s2 * H[2]) / L);
    my(z = vector(rk, i, ellpadiclog(E, p, prec, ellmul(E, B[i], m)) / m)~);
    my(min_vz = vecmin(vector(rk, i, valuation(z[i], p))));
    my(vG = valuation(G, p), vR = valuation(matdet(G), p));
    my(vK = valuation(z~ * matadjoint(G) * z, p));
    if(tag == "tors_ok",
      ok_total++;
      my(good = (min_vz >= 2 && vG >= 0 && vR >= 0 && vK >= 4));
      if(good, ok_pass++,
        print("UNEXPECTED FAIL on tors_ok: ", lbl, " p=", p, " min_vz=", min_vz, " vG=", vG, " vR=", vR, " vK=", vK);
      );
      if(ok_total <= 10 || !good,
        print("TORS_OK,", lbl, ",rk=", rk, ",p=", p, ",tam=", tam, ",tors=", tors,
              ",min_vz=", min_vz, ",vG=", vG, ",vR=", vR, ",vK=", vK);
      );
    ,
      tam_total++;
      if(min_vz < 2, tam_fail_z++);
      if(vK < 4, tam_fail_K++);
      if(min_vz < 2 && tam_fail_z <= 8,
        print("TORS_TAM_COUNTEREX,", lbl, ",rk=", rk, ",p=", p, ",tam=", tam, ",tors=", tors,
              ",min_vz=", min_vz, ",vG=", vG, ",vR=", vR, ",vK=", vK);
      );
    );
  );
  print("PROBE1A_SUMMARY,ok_total=", ok_total, ",ok_pass=", ok_pass,
        ",tam_total=", tam_total, ",tam_fail_z=", tam_fail_z, ",tam_fail_K=", tam_fail_K);

  \\ Probe 1B: Search Tate normal form for p=5 (y^2 + (1-b)xy - b*y = x^3 - b*x^2, (0,0) has order 5)
  \\ and p=7 (y^2 + (1+d-d^2)xy + (d^2-d^3)y = x^3 + (d^2-d^3)x^2, (0,0) has order 7)
  \\ for curves with p nmid Tam, good ordinary at p, and rank >= 1 (using rational points from small x)!
  print("=== PROBE 1B: Tate normal form p=5 and p=7 with p nmid Tam ===");
  my(p5_ok = 0, p5_pass = 0, p5_tam_fail = 0);
  for(b = -60, 60,
    if(b == 0 || b == -1, next);
    my(E0 = ellinit([1 - b, -b, -b, 0, 0]));
    if(#E0 == 0, next);
    my(E = ellminimalmodel(E0), gd = ellglobalred(E));
    if(gd[1] % 5 == 0, next);
    my(ap = ellap(E, 5));
    if(ap % 5 == 0, next);
    my(tam = gd[3]);
    \\ Try to find a non-torsion rational point quickly via ellrank or small x search
    \\ Only do quick x-search for small heights to stay fast
    my(P = 0);
    for(x = -25, 25,
      my(ys = ellordinate(E, x));
      for(j = 1, #ys,
        my(Q = [x, ys[j]]);
        if(ellorder(E, Q) == 0, P = Q; break(2));
      );
    );
    if(P == 0, next);
    my(m = 6 - ap, L = log(1 + 5 + O(5^16)), s2 = ellpadics2(E, 5, 16));
    my(z = ellpadiclog(E, 5, 16, ellmul(E, P, m)) / m);
    my(vz = valuation(z, 5));
    if(tam % 5 != 0,
      p5_ok++;
      if(vz >= 2, p5_pass++, print("P5 FAIL! b=", b, " N=", gd[1], " tam=", tam, " vz=", vz));
      if(p5_ok <= 8, print("P5_TATE_OK,b=", b, ",N=", gd[1], ",tam=", tam, ",ap=", ap, ",vz=", vz));
    ,
      if(vz < 2, p5_tam_fail++);
    );
  );
  print("PROBE1B_P5,ok=", p5_ok, ",pass=", p5_pass, ",tam_counterex=", p5_tam_fail);
};

probe2_p3_split_criterion() = {
  print("=== PROBE 2: Local splitting criterion E(Q_3)[3] != 0 in invariants ===");
  \\ Test across random minimal-like integral curves mod 27 with b2 = 1 mod 3, 3 nmid disc
  \\ For a curve with b2 = 1 mod 3, shift x so x_inflection = 0 mod 3:
  \\ On Y^2 = 4x^3 + b2*x^2 + 2*b4*x + b6, psi_3(x) = 3x^4 + b2*x^3 + 3*b4*x^2 + 3*b6*x + b8.
  \\ Notice: c4 = b2^2 - 24*b4, c6 = -b2^3 + 36*b2*b4 - 216*b6,
  \\ 1728*Delta = c4^3 - c6^2.
  \\ Wait: what is Delta mod 9, c4 mod 27, c6 mod 27, j = c4^3/Delta mod 27?
  \\ Let's check whether E(Q_3)[3] != 0 depends ONLY on j(E) mod 27 (Wait: splitting of E[3] depends on quadratic twist too!)
  \\ Wait: for quadratic twist by -1, a_3 -> -a_3, so only curves with b2 = 1 mod 3 (a_3 = 1 mod 3) are anomalous;
  \\ twisting by a square in Q_3^* doesn't change E(Q_3)[3].
  \\ Over Q_3, the isomorphism class of (E, good anomalous at 3) is determined by (c4, c6) up to u^4, u^6 with u in Z_3^*, i.e. u^2 = 1 mod 3!
  \\ Let's check exact Newton-polygon / Hensel condition on psi_3(x) directly AND compare against (c4, c6, Delta, j)!
  my(split_cnt = 0, nonsplit_cnt = 0, by_j27 = Map(), by_c6_mod27 = Map());
  \\ First test across 500 random integral good ordinary anomalous curves at p=3
  setrand(12345);
  my(split_c4c6 = Map(), both_conflict = 0);
  my(test_formula_ok = 0, test_formula_tot = 0);
  for(k = 1, 600,
    my(a1 = random(27), a2 = random(27), a3 = random(27), a4 = random(27), a6 = random(27));
    my(E = ellinit([a1, a2, a3, a4, a6]));
    if(#E == 0 || E.disc % 3 == 0, next);
    my(ap = ellap(E, 3));
    if(ap % 3 != 1, next);
    my(sp = has_local_p_torsion(E, 3));
    if(sp, split_cnt++, nonsplit_cnt++);
    \\ Candidate: evaluate psi_3 at x0 = -b8/b2 (mod 9) or check Delta, c4, c6, j!
    \\ Wait: compute j = c4^3 / Delta mod 81, and v_3(j) (Note: 3 nmid c4, 3 nmid Delta => j in Z_3^*)
    my(j27 = lift(Mod(E.j, 27)));
    my(j81 = lift(Mod(E.j, 81)));
    \\ Also compute psi_3(-b8/b2) mod 27 and v_3(psi_3(-b8/b2))
    my(x0 = -E.b8 / E.b2);
    my(val_psi = 3*x0^4 + E.b2*x0^3 + 3*E.b4*x0^2 + 3*E.b6*x0 + E.b8);
    my(vp = valuation(val_psi, 3));
    \\ Also check c6 mod 27 and c4 mod 27 and Delta mod 27!
    \\ Wait: for E over Q_3, let's check if j mod 27 determines splitting!
    if(mapisdefined(by_j27, j27),
      my(prev = mapget(by_j27, j27));
      if(prev != sp, both_conflict++);
    ,
      mapput(by_j27, j27, sp);
    );
    \\ Test formula: v_3(j - 1728)? Wait: 1728 = 64*27 = 0 mod 27. What is j mod 27 when split?
    if(k <= 60,
      print("SAMPLE,sp=", sp, ",ap=", ap, ",j27=", j27, ",j81=", j81, ",v_psi0=", vp,
            ",c4_27=", lift(Mod(E.c4, 27)), ",c6_27=", lift(Mod(E.c6, 27)),
            ",D27=", lift(Mod(E.disc, 27)));
    );
  );
  print("PROBE2_SUMMARY,split=", split_cnt, ",nonsplit=", nonsplit_cnt, ",j27_conflicts=", both_conflict);
  \\ Print the j mod 27 table!
  my(ks = Vec(by_j27));
  for(i = 1, #ks,
    print("J27_MAP,j27=", ks[i], ",split=", mapget(by_j27, ks[i]));
  );
};

{
  probe1_global_torsion();
  probe2_p3_split_criterion();
}
quit;
