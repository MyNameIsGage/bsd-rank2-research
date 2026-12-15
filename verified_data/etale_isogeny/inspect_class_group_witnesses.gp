\\ Verify the two explicit class-group witnesses: 37b1^(-239) and 91b1^(-239)
\\ Both have p = 3, r = 2, 3 \nmid Tam(E), 3 \nmid Tam(Ep), tors = (1, 1), h(Q(sqrt(-239))) = 15 = 3*5.

redpt(C, P, p, h) = if(P == [0] || denominator(P[1]) % p == 0, [0], ellmul(C, Mod(P, p), h));

has_local_p_torsion(E, p) = {
  my(f = elldivpol(E, p), rts = polrootspadic(f, p, 14), x, disc_y);
  for(i = 1, #rts,
    x = rts[i];
    disc_y = 4*(x^3 + E.a2*x^2 + E.a4*x + E.a6) + (E.a1*x + E.a3)^2;
    if(issquare(disc_y), return(1));
  );
  0;
};

in_phiQ(E, phi_v, ur, Q) = {
  if(Q == [0], return([1, [0]]));
  my(xv = ur[1]^2 * Q[1] + ur[2]);
  my(poly = phi_v[1] - xv * phi_v[3]^2);
  my(fac = factor(poly));
  for(fi = 1, matsize(fac)[1],
    if(poldegree(fac[fi, 1]) == 1,
      my(xq = -polcoef(fac[fi,1],0)/polcoef(fac[fi,1],1));
      my(dy = 4*(xq^3 + E.a2*xq^2 + E.a4*xq + E.a6) + (E.a1*xq + E.a3)^2);
      if(issquare(dy), return([1, [xq, (sqrt(dy) - E.a1*xq - E.a3)/2]]));
    );
  );
  [0, []];
};

in_phiQp(E, phi_v, ur, Q, p) = {
  if(Q == [0], return(1));
  my(xv = ur[1]^2 * Q[1] + ur[2]);
  my(poly = phi_v[1] - xv * phi_v[3]^2);
  poly = poly * denominator(content(poly));
  my(rts = polrootspadic(poly, p, 14));
  for(i = 1, #rts,
    my(xp = rts[i]);
    my(dy = 4*(xp^3 + E.a2*xp^2 + E.a4*xp + E.a6) + (E.a1*xp + E.a3)^2);
    if(issquare(dy), return(1));
  );
  0;
};

check_3sat(E, pts) = {
  my(r = #pts, M3 = ellisogeny(E, elldivpol(E, 3)));
  for(a = 0, 2, for(b = 0, if(r==2, 2, 0),
    if(a == 0 && b == 0, next);
    if(a == 2 || (a == 0 && b == 2), next);
    my(P = elladd(E, ellmul(E, pts[1], a), if(r==2, ellmul(E, pts[2], b), [0])));
    my(poly = M3[2][1] - P[1] * M3[2][3]^2);
    my(fac = factor(poly));
    for(fi = 1, matsize(fac)[1],
      if(poldegree(fac[fi,1]) == 1,
        my(xq = -polcoef(fac[fi,1],0)/polcoef(fac[fi,1],1));
        my(dy = 4*(xq^3 + E.a2*xq^2 + E.a4*xq + E.a6) + (E.a1*xq + E.a3)^2);
        if(issquare(dy), return([0, a, b, [xq, (sqrt(dy)-E.a1*xq-E.a3)/2]]));
      );
    );
  ));
  [1];
};

inspect_witness(name, E_aa) = {
  print("=========================================");
  print("WITNESS: ", name);
  my(E = ellminimalmodel(ellinit(E_aa)));
  my(M = ellisomat(E, 3), Ep = 0, phi_v = 0, ur = 0, f = 0);
  for(k = 1, #M[1],
    if(M[2][1,k] != 3, next);
    f = M[1][k][2][3];
    my([Ev_a, pv] = ellisogeny(E, f));
    my(u_tmp, Em = ellminimalmodel(ellinit(Ev_a), &u_tmp));
    if(valuation(u_tmp[1], 3) == 0, Ep = Em; phi_v = pv; ur = u_tmp; break);
  );
  my(rkE = ellrank(E, 0), rkEp = ellrank(Ep, 0));
  print("E  = ", E[1..5], " N=", ellglobalred(E)[1], " tam=", ellglobalred(E)[3], " tors=", elltors(E)[1], " rank=", rkE[1..2], " #pts=", #rkE[4]);
  print("Ep = ", Ep[1..5], " N=", ellglobalred(Ep)[1], " tam=", ellglobalred(Ep)[3], " tors=", elltors(Ep)[1], " rank=", rkEp[1..2], " #pts=", #rkEp[4]);
  my(Bp = rkEp[4], B = rkE[4]);
  print("3-saturated on Ep? ", check_3sat(Ep, Bp));
  print("3-saturated on E?  ", check_3sat(E, B));
  my(C = ellinit(E[1..5], 3), Cp = ellinit(Ep[1..5], 3));
  my(m = ellcard(C), h = m/3);
  print("m = ", m, " lt(E) = ", has_local_p_torsion(E, 3), " lt(Ep) = ", has_local_p_torsion(Ep, 3));
  print("On Ep: redpt(Q_i) = ", apply(Q -> redpt(Cp, Q, 3, h), Bp));
  print("On E:  redpt(P_i) = ", apply(P -> redpt(C, P, 3, h), B));
  print("On Ep: Q_i in phi(E(Q_3))? ", apply(Q -> in_phiQp(E, phi_v, ur, Q, 3), Bp));
  for(c1 = 0, 2, for(c2 = 0, 2,
    if(c1 == 0 && c2 == 0, next);
    if(c1 == 2 || (c1 == 0 && c2 == 2), next);
    my(Q = elladd(Ep, ellmul(Ep, Bp[1], c1), ellmul(Ep, Bp[2], c2)));
    my(res = in_phiQ(E, phi_v, ur, Q));
    print("  ", c1, "*Q1 + ", c2, "*Q2 in phi(E(Q))? ", res[1]);
  ));
  my(Hmat = ellheightmatrix(Ep, Bp), Mphi = matrix(2, 2));
  for(c = 1, 2,
    my(Q = ellchangepoint(ellisogenyapply(phi_v, B[c]), ur));
    my(v = vector(2, i, ellheight(Ep, Bp[i], Q))~);
    my(cc = apply(round, Vec(matsolve(Hmat, v))));
    my(Rchk = elladd(Ep, ellmul(Ep, Bp[1], cc[1]), ellmul(Ep, Bp[2], cc[2])));
    if(Rchk != Q, print("  NOTE: phi(B[", c, "]) not integral in Bp (non-3-index?); c_real=", Vec(matsolve(Hmat, v))));
    Mphi[1, c] = cc[1]; Mphi[2, c] = cc[2];
  );
  print("M_phi = ", Mphi, " |det| = ", abs(matdet(Mphi)), " v_3(det) = ", valuation(matdet(Mphi), 3));
  my(n = 24, L = log(1 + 3 + O(3^n)));
  my(s2E = ellpadics2(E, 3, n), HE = ellpadicheightmatrix(E, 3, n, B), GE = (HE[1] - s2E*HE[2])/L);
  my(zE = vector(2, i, ellpadiclog(E, 3, n, ellmul(E, B[i], m))/m)~);
  my(RE = matdet(GE), KE = zE~ * matadjoint(GE) * zE);
  my(s2Ep = ellpadics2(Ep, 3, n), HEp = ellpadicheightmatrix(Ep, 3, n, Bp), GEp = (HEp[1] - s2Ep*HEp[2])/L);
  my(zEp = vector(2, i, ellpadiclog(Ep, 3, n, ellmul(Ep, Bp[i], m))/m)~);
  my(REp = matdet(GEp), KEp = zEp~ * matadjoint(GEp) * zEp);
  print("E : vG=", valuation(GE, 3), " vR=", valuation(RE, 3), " vK=", valuation(KE, 3), " vz=", apply(t->valuation(t,3), Vec(zE)));
  print("Ep: vG=", valuation(GEp, 3), " vR=", valuation(REp, 3), " vK=", valuation(KEp, 3), " vz=", apply(t->valuation(t,3), Vec(zEp)));
  \\ Check exact identities using actual index det_real (in case 2-index != 1)
  my(a = valuation(matdet(Mphi), 3), u = ur[1]);
  print("v_3(R_Ep) - v_3(R_E) = ", valuation(REp,3) - valuation(RE,3), " vs r - 2a = ", 2 - 2*a);
  print("v_3(K_Ep) - v_3(K_E) = ", valuation(KEp,3) - valuation(KE,3), " vs r - 1 - 2a = ", 1 - 2*a);
  \\ Check kernel splitting field!
  my(xq = -polcoef(f,0)/polcoef(f,1));
  my(dy = 4*(xq^3 + E.a2*xq^2 + E.a4*xq + E.a6) + (E.a1*xq + E.a3)^2);
  print("Kernel poly f = ", f, ", core(dy) = ", core(numerator(dy)*denominator(dy)));
};

inspect_witness("37b1^(-239)", [0, 1, 1, -1332823, 573062730]);
inspect_witness("91b1^(-239)", [0, 1, 1, -418887, -104677935]);
quit;
