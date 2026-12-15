default(parisizemax, "1G");
read("seeds_p5_p7.gp");

has_p_div(E, P, p) = {
  if(P == [0], return([0, 0]));
  my(xP = P[1], m = ellxn(E, p), num = m[1], den = m[2]);
  my(poly = numerator(num - xP * den));
  my(facs = factor(poly)[,1]);
  for(k = 1, #facs,
    if(poldegree(facs[k]) == 1,
      my(rx = -polcoeff(facs[k], 0) / polcoeff(facs[k], 1));
      my(ys = ellordinate(E, rx));
      for(j = 1, #ys,
        if(ellmul(E, [rx, ys[j]], p) == P, return([1, [rx, ys[j]]]));
      );
    );
  );
  return([0, 0]);
};

sat_at_p(E, P1, P2, p) = {
  my(changed = 1);
  while(changed,
    changed = 0;
    my(r = has_p_div(E, P1, p));
    if(r[1], P1 = r[2]; changed = 1; next());
    for(k = 0, p - 1,
      my(Q = elladd(E, P2, ellmul(E, P1, k)));
      r = has_p_div(E, Q, p);
      if(r[1], P2 = r[2]; changed = 1; break());
    );
  );
  return([P1, P2]);
};

hits_by_p = [0, 0, 0, 0, 0, 0, 0];

/* First pass: collect primes where c_q(E0) is divisible by p_target, require >= 2 of them stay split */
hunt_one_seed(label, ainvs, p_target, Nmax) = {
  my(E0 = ellinit(ainvs));
  my(N0 = ellglobalred(E0)[1], ap0 = ellap(E0, p_target));
  my(iso0 = ellisomat(E0), M0 = iso0[1]);
  /* Find which primes q | N0 have p | c_q on some curve in class */
  my(fN0 = factor(N0)[,1], drop_qs = List());
  for(j = 1, #fN0,
    my(q = fN0[j], has_p = 0);
    for(i = 1, #M0,
      my(Ei = ellminimalmodel(ellinit(M0[i][1])));
      if(elllocalred(Ei, q)[4] % p_target == 0, has_p = 1; break());
    );
    if(has_p, listput(drop_qs, q));
  );
  drop_qs = Vec(drop_qs);
  my(Dmax = min(500, max(120, floor(sqrt(Nmax / N0)) * 3)));
  my(c_pass = 0, c_rk2 = 0);
  for(absD = 2, Dmax,
    forstep(sgn = 1, -1, -2,
      my(D = sgn * absD);
      if(!isfundamental(D), next());
      if(gcd(D, p_target) != 1, next());
      my(apD = kronecker(D, p_target) * ap0);
      if(apD % p_target == 0 || (p_target + 1 - apD) % p_target == 0, next());
      /* Count how many drop_qs stay split (kronecker(D, q) == 1) */
      my(sp = 0);
      for(j = 1, #drop_qs, if(kronecker(D, drop_qs[j]) == 1, sp++));
      /* Need at least 3 split if D>0 (gives p^4 with Omega) or 2 split (gives p^2) */
      if(sp < 2, next());
      my(Ed = ellminimalmodel(ellinit(elltwist(E0, D))));
      my(Nd = ellglobalred(Ed)[1]);
      if(Nd > Nmax, next());
      if(ellrootno(Ed) != 1, next());
      my(iso = ellisomat(Ed), M = iso[1]);
      my(bsds = vector(#M, i, ellbsd(ellminimalmodel(ellinit(M[i][1])))));
      my(bmax = vecmax(bsds), bmin = vecmin(bsds));
      if(bmax / bmin < p_target^2 - 0.5, next());
      c_pass++;
      my(L0 = lfun(Ed, 1));
      if(abs(L0) > 1e-5, next());
      my(L2 = lfun(Ed, 1, 2) / 2);
      if(abs(L2) < 1e-5, next());
      c_rk2++;
      my(best_idx = 1);
      for(i = 1, #M, if(bsds[i] > bsds[best_idx], best_idx = i));
      my(Eb = ellminimalmodel(ellinit(M[best_idx][1])));
      my(er = iferr(ellrank(Eb), err, 0));
      if(type(er) != "t_VEC" || #er[4] < 2,
        print("  [RK2-HARD] ", label, "^(", D, ") p=", p_target, " N=", Nd, " bsd_ratio=", round(bmax/bmin));
        next();
      );
      my(P1 = er[4][1], P2 = er[4][2], S, urst);
      forprime(q = 2, max(p_target, 5), S = sat_at_p(Eb, P1, P2, q); P1 = S[1]; P2 = S[2]);
      iso = ellisomat(Eb);
      M = iso[1];
      for(i = 1, #M,
        my(E_raw = ellinit(M[i][1]), phi = M[i][2]);
        my(Q1 = ellisogenyapply(phi, P1), Q2 = ellisogenyapply(phi, P2));
        my(Ei = ellminimalmodel(E_raw, &urst));
        Q1 = ellchangepoint(Q1, urst);
        Q2 = ellchangepoint(Q2, urst);
        S = sat_at_p(Ei, Q1, Q2, p_target); Q1 = S[1]; Q2 = S[2];
        if(p_target != 2, S = sat_at_p(Ei, Q1, Q2, 2); Q1 = S[1]; Q2 = S[2]);
        my(reg = matdet(ellheightmatrix(Ei, [Q1, Q2])));
        my(bsd = ellbsd(Ei));
        my(sha = L2 / (bsd * reg));
        my(tam = ellglobalred(Ei)[3], tor = elltors(Ei)[1]);
        if(sha > 1.5 && (round(sha) % p_target == 0) && (tam % p_target != 0),
          hits_by_p[p_target]++;
          print("HIT! ", label, "^(", D, ") #", i,
                " N=", Nd, " sqf=", issquarefree(Nd),
                " sha=", round(sha), " (", Strprintf("%.6f", sha), ")",
                " p=", p_target, " ap=", apD, " tam=", tam, " tors=", tor,
                " cinf=", if(Ei.disc > 0, 2, 1),
                " ainvs=", Ei[1..5], " pts=", [Q1, Q2]);
        );
      );
      if(hits_by_p[p_target] >= 4, return(1));
    );
  );
  if(c_rk2 > 0, print("  (seed ", label, " p=", p_target, ": pass=", c_pass, " rk2=", c_rk2, ")"));
  return(0);
};

{
  for(k = 1, #SEEDS,
    my(s = SEEDS[k], lbl = s[1], a = s[2], p = s[3]);
    if(hits_by_p[p] >= 4, next());
    my(Nmax = if(p == 3, 12000000, if(p == 5, 25000000, 40000000)));
    hunt_one_seed(lbl, a, p, Nmax);
  );
  print("DONE. Hits by p (3, 5, 7): ", [hits_by_p[3], hits_by_p[5], hits_by_p[7]]);
}
quit;
