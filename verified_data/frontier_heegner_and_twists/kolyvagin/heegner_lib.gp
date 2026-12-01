/* Heegner points of conductor c on an optimal curve E of conductor N over K = Q(sqrt(D)) (Claude, 2026-12-01).
   heeg_forms(N, D, c, beta): for each class of Pic(O_c) (disc D c^2) one Heegner form [N a, B, C] with
   B = beta mod 2N, primitive, smallest a found; returned in the order g^0, g^1, ... for a generator g. */
heeg_forms(N, D, c, beta) =
{
  my(Dp = D*c^2, h = qfbclassno(Dp), found = Map(), res = List(), g, cls);
  for (a = 1, 200,
    my(A = N*a);
    for (B0 = -A, A, my(B = B0); if ((B - beta) % (2*N), next);
      if ((B^2 - Dp) % (4*A), next); my(C = (B^2 - Dp)/(4*A));
      if (gcd([A, B, C]) != 1, next);
      my(r = qfbred(Qfb(A, B, C)), key = Str(Vec(r)));
      if (!mapisdefined(found, key), mapput(found, key, [A, B, C])));
    if (#found == h, break));
  if (#found != h, error("not all classes found"));
  /* generator of the class group (assumed cyclic here) */
  my(cands = [qfbred(Qfb(Vec(mapget(found, k)))) | k <- Vec(found)]);
  g = 0; for (i = 1, #cands, my(q = cands[i], o = 1, t = q); while (Vec(qfbred(t)) != Vec(qfbred(qfbpow(q, 0))), t = qfbcomp(t, q); o++);
    if (o == h, g = q; break));
  if (!g, error("class group not cyclic"));
  for (i = 0, h - 1, cls = Str(Vec(qfbred(qfbpow(g, i)))); listput(res, mapget(found, cls)));
  Vec(res);
}
/* z = sum a_n/n q^n at tau = (-B + sqrt(Dp))/(2A) */
heeg_z(an, f) =
{
  my(A = f[1], B = f[2], tau = (-B + sqrt(B^2 - 4*A*f[3]))/(2*A), q = exp(2*Pi*I*tau), s = 0., qn = 1);
  for (n = 1, #an, qn *= q; s += an[n]/n * qn);
  s;
}
nterms(f, digits) = ceil(digits*log(10) / (2*Pi*imag((-f[2] + sqrt(f[2]^2 - 4*f[1]*f[3]))/(2*f[1])))) + 20;
/* reduce z modulo the period lattice; return [u, v] real coordinates in the basis w1, w2 */
latcoords(E, z) = matsolve([real(E.omega[1]), real(E.omega[2]); imag(E.omega[1]), imag(E.omega[2])], [real(z); imag(z)]);
