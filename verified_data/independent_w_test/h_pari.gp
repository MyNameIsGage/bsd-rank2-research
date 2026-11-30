\\ Implementation A for h_r: PARI msfromell/mseval, summing every a in (Z/r)^x directly
\\ (no plus-symmetry shortcut, no continued fractions of ours, no Manin table of ours).
\\ PARI's symbol xp is converted to Omega_0 units by a factor s fixed from closed paths
\\ {inf -> a/N}, integrated numerically from the q-expansion here (see pari_scale).
\\ Written from scratch for the independent w-test.

\\ s such that M+ (Omega_0 units) = s * mseval(M, xp, path).
pari_scale(E, M, xp) = { my(N = ellglobalred(E)[1], K = 12*N, an = ellan(E, K), Om = E.omega[1], best = [], a, d, z0, z1, val, ms);
  for(a = 1, N - 1, if(gcd(a, N) != 1, next);
    d = lift(Mod(a, N)^-1); z0 = (-d + I)/N; z1 = a/N + I/N;
    val = real(sum(n = 1, K, an[n]/n * (exp(2*Pi*I*n*z1) - exp(2*Pi*I*n*z0)))) / Om;
    ms = mseval(M, xp, [oo, a/N]);
    if(ms != 0, best = concat(best, [val/ms]));
    if(#best >= 6, break));
  best; }

hpari(E, M, xp, s, q, r, g) = { my(B = vector(q), a = 1, H = 0, j);
  for(k = 0, r - 2, B[k % q + 1] += mseval(M, xp, [oo, a/r]); a = a*g % r);
  B = s * B;
  for(jj = 0, q - 1, j = (q - jj) % q; H += B[jj + 1] * binomial(j, 2));
  [H, B]; }
