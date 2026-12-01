/* Images of the rational basis P=(0,0), Q=(1,0) of 389a1 in E(F_l)/q for admissible l with
   one-dimensional E(F_l)[q] (so E(F_l)/q is a line). For such l the q-Sylow subgroup is cyclic;
   with h = #E(F_l)/q^v and T a generator of the q-Sylow, lambda_X = log_T(h X) mod q.
   Only the ratio [lambda_P : lambda_Q] in P^1(F_q) is canonical. Claude, 2026-12-01.
   Input: a vector L = [[q, l], ...] is defined before this file is read. */
E = ellinit([0,1,1,-2,0]); P = [0,0]; Q = [1,0];
lam(q, l) =
{
  my(G = ellinit(E, l), N = ellcard(G), v = valuation(N, q), h = N / q^v, cyc = G.cyc, gens = G.gen, T, o, xp, xq);
  if (#cyc == 2 && cyc[2] % q == 0, return([q, l, "2dim"]));
  /* generator of the cyclic q-Sylow: (cyc[1]/q^v) * gens[1] has order q^v */
  T = ellmul(G, gens[1], cyc[1] / q^v);
  o = q^v;
  xp = elllog(G, ellmul(G, P, h), T, o) % q;
  xq = elllog(G, ellmul(G, Q, h), T, o) % q;
  /* PARI's generators are random, so normalize to a point of P^1(F_q): first nonzero coordinate 1 */
  if (xp % q, [q, l, 1, lift(Mod(xq, q) / xp)], if (xq % q, [q, l, 0, 1], [q, l, 0, 0]));
}
{ foreach(L, x, print("LAM ", lam(x[1], x[2]))); }
quit
