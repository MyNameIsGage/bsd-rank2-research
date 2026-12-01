/* Length-one Kurihara numbers mod 5 from twisted L-values (Claude, 2026-12-01; new code).
   For admissible l (l = 1 mod 5, a_l = l + 1 mod 5) and j(a) = log_g(a) mod 5 in [0,4] (g least primitive root),
       D_l = sum_a j(a) M+(a/l),   M+ = Re{oo -> a/l} / Omega_0  (Omega_0 = E.omega[1]).
   Fourier: j = sum_m c_m chi^m with chi(g) = zeta_5, c_m = (1/5) sum_k k zeta_5^(-mk). Each chi^m is even (l = 1 mod 10),
   so sum_a chi^m(a) M+(a/l) = tau(chi^m) L(E, chi^-m, 1) / Omega_0, and the m = 0 term vanishes when L(E,1) = 0.
   Pairs m, 5-m are complex conjugate, so two L-values per prime suffice.
   Input: E (ellinit), K (number of admissible primes), optional MS = [M, xp] for a direct mseval comparison. */
default(realprecision, 28);
z5 = exp(2*Pi*I/5);
cm(m) = sum(k = 0, 4, k * z5^(-m*k)) / 5;
adm(E, K) = { my(N = ellglobalred(E)[1], out = List()); forprime (l = 11, 10^5, if (#out >= K, break); if (N % l == 0 || l % 5 != 1, next); if ((ellap(E, l) - 2) % 5, next); listput(out, l)); Vec(out) };
len1(E, l) =
{
  my(G = znstar(l, 1), g = lift(znprimroot(l)), gG = lift(G.gen[1]), sh, Dz = 0., t0 = getabstime(), Lm = vector(4));
  /* the character on G sends gG to exp(2 pi i e / (l-1)); we want chi(g) = zeta_5: chi = e*(l-1)/5 with e chosen so that */
  sh = znlog(Mod(g, l), Mod(gG, l));            /* g = gG^sh */
  for (m = 1, 2,
    my(e = lift(Mod(m * (l - 1) / 5, l - 1) * Mod(sh, l - 1)^(-1)), /* chi^m(gG) = exp(2 pi i e/(l-1)) gives chi^m(g) = zeta5^m */
       cv = a -> exp(2*Pi*I*e*znlog(Mod(a, l), Mod(gG, l))/(l - 1)),
       tau = sum(a = 1, l - 1, cv(a) * exp(2*Pi*I*a/l)),
       L = lfun(lfuntwist(E, [G, [(l - 1) - e]]), 1));
    Lm[m] = tau * L / E.omega[1]; Lm[5 - m] = conj(Lm[m]));
  Dz = sum(m = 1, 4, cm(m) * Lm[m]);
  [l, real(Dz), abs(imag(Dz)), (getabstime() - t0)/1000.];
}
