\\ Step 2: Verify minimal Weierstrass models, invariants, rank=2, non-CM, and saturated generators
\\ for 389a1 (control) and the 5 new rank-2 curves: 433a1, 446d1, 563a1, 571b1, 643a1.

default(realprecision, 38);

{
curves = [
  ["389a1", [0, 1, 1, -2, 0],   [[0,0], [1,0]],   389],
  ["433a1", [1, 0, 0, 0, 1],    [[0,1], [-1,1]],  433],
  ["446d1", [1, -1, 0, -4, 4],  [[2,0], [1,0]],   446],
  ["563a1", [1, 1, 1, -15, 16], [[2,-2], [4,4]],  563],
  ["571b1", [0, 1, 1, -4, 2],   [[1,0], [0,1]],   571],
  ["643a1", [1, 0, 0, -4, 3],   [[1,0], [2,1]],   643]
];

cm_j = vecsort([0, 1728, -3375, 8000, -32768, 54000, 287496, -884736, -12288000, 16581375, -884736000, -147197952000, -262537412640768000]);
}

check_sat_prime(E, P, Q, ell) = {
  my(R);
  for(b = 0, ell - 1,
    R = elladd(E, P, ellmul(E, Q, b));
    if(ellisdivisible(E, R, ell), return(0));
  );
  if(ellisdivisible(E, Q, ell), return(0));
  return(1);
};

{
for(i = 1, #curves,
  my(name = curves[i][1], model = curves[i][2], gens = curves[i][3], Nexp = curves[i][4]);
  my(E = ellinit(model), red = ellglobalred(E), N = red[1], cprod = red[3]);
  my(Emin = ellminimalmodel(E), is_min = (E.disc == Emin.disc && Vec(E[1..5]) == Vec(Emin[1..5])));
  my(tors = elltors(E), P = gens[1], Q = gens[2]);
  my(on_E = ellisoncurve(E, P) && ellisoncurve(E, Q));
  my(H = ellheightmatrix(E, [P, Q]), reg = matdet(H));
  my(ar = ellanalyticrank(E), r_an = ar[1], Lder = ar[2]);
  my(c_inf = if(E.disc > 0, 2, 1));
  my(omega = c_inf * E.omega[1]);
  my(sha_an = (Lder / 2) / (omega * reg * cprod / tors[1]^2));
  my(bad = factor(N)[,1]~, tams = vector(#bad, k, [bad[k], elllocalred(E, bad[k])[4]]));
  my(is_cm = vecsearch(cm_j, E.j) > 0);
  my(id_str = iferr(ellidentify(E)[1][1], e, "no-elldata"));
  my(sat_ok = 1);
  forprime(ell = 2, 19,
    if(!check_sat_prime(E, P, Q, ell), sat_ok = 0; break);
  );
  my(PQ = elladd(E, P, Q));
  my(pts = [P, Q, PQ], sing_flags = vector(#bad, k,
    my(l = bad[k], bad_pts = []);
    for(j = 1, 3,
      my(pt = pts[j]);
      my(x = pt[1], y = pt[2], dx = 3*x^2 + 2*E.a2*x + E.a4 - E.a1*y, dy = 2*y + E.a1*x + E.a3);
      if(valuation(x, l) >= 0 && valuation(y, l) >= 0 && valuation(dx, l) > 0 && valuation(dy, l) > 0,
        bad_pts = concat(bad_pts, [j])
      )
    );
    [l, bad_pts]
  ));
  printf("CURVE %s | id=%s | model=%Ps | N=%d (ok=%d) | min=%d | disc=%d | j=%Ps | nonCM=%d\n",
    name, id_str, model, N, N==Nexp, is_min, E.disc, E.j, !is_cm);
  printf("  tors=%d | r_an=%d | on_E=%d | P+Q=%Ps | reg=%.12f | sha_an=%.12f | sat_2_19=%d\n",
    tors[1], r_an, on_E, PQ, reg, sha_an, sat_ok);
  printf("  c_inf=%d | Tam=%d | local_tams=%Ps | bad_pt_sing=%Ps\n",
    c_inf, cprod, tams, sing_flags);
  printf("  b2=%d, b4=%d, b6=%d, b8=%d\n", E.b2, E.b4, E.b6, E.b8);
);
}
quit(0);
