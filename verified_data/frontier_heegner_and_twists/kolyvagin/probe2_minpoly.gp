\r heegner_lib.gp
E = ellinit([0,1,1,-2,0]); N = 389; D = -7; ell = 5;
beta = 0; for (b = 0, 2*N - 1, if ((b^2 - D) % (4*N) == 0, beta = b; break));
F5 = heeg_forms(N, D, ell, (ell*beta) % (2*N)); h = #F5;
/* P' = sum c_i sigma^i y_5, c_i = i centred mod 3: same class as D_5 y_5 modulo 3E(K[5]) */
cc = vector(h, k, centerlift(Mod(k - 1, 3)));
print("c_i = ", cc);
minpoly_at(dig) =
{
  default(realprecision, dig + 20);
  my(M = vecmax([nterms(f, dig + 20) | f <- F5]), an = ellan(E, M), Z, xs, f);
  Z = [heeg_z(an, f) | f <- F5];
  xs = vector(h, j, ellztopoint(E, sum(i = 0, h - 1, cc[i+1]*Z[(i + j - 1) % h + 1]))[1]);
  f = prod(j = 1, h, (x - xs[j])*(x - conj(xs[j])));
  [real(f), xs, M];
}
{
foreach([300, 600], dig, my(t = getabstime(), r = minpoly_at(dig), f = r[1]);
  print("digits ", dig, "  terms ", r[3], "  time ", (getabstime() - t)/1000., " s");
  print("  log10 |coeffs|: ", [round(log(abs(polcoef(f, k)) + 1e-300)/log(10)) | k <- [0..12]]);
  print("  bestappr: ", [bestappr(polcoef(f, k), 10^(dig/3)) | k <- [0..12]]));
}
