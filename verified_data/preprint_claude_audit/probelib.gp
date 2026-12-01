/* Shared routines for the discovery probes (Claude, 2026-12-01). New code; direct PARI mseval only.
   Kurihara derivative of length k at n = l1...lk:  D_n = sum_{a in (Z/n)^x} prod_i j_i(a) * M+(a/n),
   j_i = least-primitive-root discrete log mod l_i reduced into [0,q-1]; M+ = mseval of msfromell(E,1)
   on {oo -> a/n} (identity-component period units; checked by calib below). */
default(realprecision, 38);
logtab(l, q) = { my(g = znprimroot(l), T = vector(l - 1), x = Mod(1, l)); for (k = 0, l - 2, T[lift(x)] = k % q; x *= g); T };
modq(x, q) = lift(Mod(numerator(x), q) / denominator(x));

kur1(M, xp, l, q) = { my(T = logtab(l, q), D = 0); for (a = 1, l - 1, D += T[a] * mseval(M, xp, [oo, a / l])); D };
kur2(M, xp, l1, l2, q) =
{
  my(n = l1 * l2, T1 = logtab(l1, q), T2 = logtab(l2, q), D = 0);
  for (a = 1, n - 1, my(x1 = a % l1, x2 = a % l2); if (x1 && x2, D += T1[x1] * T2[x2] * mseval(M, xp, [oo, a / n])));
  D;
}

/* admissible primes for q: l not dividing N q, l = 1 mod q, a_l = l + 1 mod q; returns [l, a_l, dim E(F_l)[q]] */
admissible(E, q, K) =
{
  my(N = ellglobalred(E)[1], out = List());
  forprime (l = 2, 10^7, if (#out >= K, break); if (N % l == 0 || l == q || l % q != 1, next);
    my(a = ellap(E, l)); if ((a - 2) % q, next);
    listput(out, [l, a, #select(d -> d % q == 0, ellgroup(E, l))]));
  Vec(out);
}

/* image of the points pts in the line E(F_l)/q (one-dimensional q-part), normalized in P^1(F_q) */
slope(E, pts, q, l) =
{
  my(G = ellinit(E, l), Nn = ellcard(G), v = valuation(Nn, q), h = Nn / q^v, cyc = G.cyc, gens = G.gen, T, xs);
  if (#cyc == 2 && cyc[2] % q == 0, return("2dim"));
  T = ellmul(G, gens[1], cyc[1] / q^v);
  xs = apply(P -> elllog(G, ellmul(G, P, h), T, q^v) % q, pts);
  if (xs[1] % q, [1, lift(Mod(xs[2], q) / xs[1])], if (xs[2] % q, [0, 1], [0, 0]));
}

/* closed-path calibration of the symbol against numerical integration of the newform (period Omega_0) */
Fser(an, tau) = { my(qq = exp(2*Pi*I*tau), s = 0., qn = 1.); for (n = 1, #an, qn *= qq; s += an[n] / n * qn); s };
calib(E, M, xp, n) =
{
  my(N = ellglobalred(E)[1], c = N, an = ellan(E, ceil(9.5 * N)), om0 = E.omega[1], cnt = 0, d = 0, err = 0., nz = 0);
  while (cnt < n, d++; if (gcd(d, c) != 1, next);
    my(aa = lift(Mod(d, c)^-1), bb = (aa * d - 1) / c, tau = (-d + I) / c, gt, num, ms);
    gt = (aa * tau + bb) / (c * tau + d);
    num = real(Fser(an, gt) - Fser(an, tau)) / om0;
    ms = mseval(M, xp, [oo, aa / c]);
    err = max(err, abs(ms - num)); nz += (ms != 0); cnt++);
  [err, nz];
}

/* irreducibility witness of rho-bar_q: a good l with a_l^2 - 4l a nonsquare mod q */
irrwit(E, q) = { my(N = ellglobalred(E)[1]); forprime (l = 2, 10^4, if (N % l == 0 || l == q, next); my(d = Mod(ellap(E, l)^2 - 4*l, q)); if (d != 0 && !issquare(d), return([l, lift(d)]))); 0 };
