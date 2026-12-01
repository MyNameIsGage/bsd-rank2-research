/* Local data for Codex's Tate-weighted determinant formula, computed independently (Claude, 2026-12-01).
   For an admissible l with cyclic q-Sylow of E(F_l): H = first group generator (it generates D/qD),
   v_l = coordinates (x, y) of P=(0,0), Q=(1,0) in D/qD with respect to H, T = [#D/q] H,
   b_l = log_zeta( t ),  zeta = g^((l-1)/q) with g the least primitive root mod l, where t is the
   reduced Tate pairing of (T, H) (torsion first). PARI's elltatepairing output is tested: if it already has
   order dividing q it is used as is, otherwise it is raised to (l-1)/q.
   Input: L = [[q, l], ...]. Output lines "W q l x y b reduced_flag". */
E = ellinit([0,1,1,-2,0]); P = [0,0]; Q = [1,0];
w(q, l) =
{
  my(G = ellinit(E, l), N = ellcard(G), v = valuation(N, q), cyc = G.cyc, gens = G.gen, H, h, Hq, xs, T, t, red, z, b);
  if (#cyc == 2 && cyc[2] % q == 0, return([q, l, "2dim"]));
  H = gens[1]; h = N / q^v; Hq = ellmul(G, H, h);
  xs = apply(X -> elllog(G, ellmul(G, X, h), Hq, q^v) % q, [P, Q]);
  T = ellmul(G, H, N / q);
  t = elltatepairing(G, T, H, q);
  red = (t^q == 1);
  if (!red, t = t^((l - 1) / q));
  z = Mod(lift(znprimroot(l)), l)^((l - 1) / q);
  b = znlog(t, z, q) % q;
  [q, l, xs[1], xs[2], b, red];
}
{ foreach(L, u, my(r = w(u[1], u[2])); print("W ", r)); }
