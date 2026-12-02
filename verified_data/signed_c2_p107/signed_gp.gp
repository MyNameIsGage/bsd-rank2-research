\\ Independent GP implementation of Pollack's signed L-functions from Mazur-Tate layers.
\\ No Manin table, no C: every symbol is mseval(M,phi,[oo,x]) on msfromell(E,1).
\\
\\ Conventions (derived in README.md):
\\   gamma = 1+p, T = [gamma]-1, trivial Teichmuller branch, lambda(x) = mseval([oo,x]).
\\   theta_n = sum_{a in (Z/p^(n+1))^*} lambda(a/p^(n+1)) (1+T)^{j(a)},  <a> = gamma^j(a).
\\   L_alpha = L^+ log^+ + alpha L^- log^-,  alpha^2 = -p,
\\   log^+ = (1/p) prod_{m even>=2} Phi_{p^m}(1+T)/p,  log^- = (1/p) prod_{m odd>=1} Phi_{p^m}(1+T)/p.
\\ Then  n = 2k+1:  theta_n == (-1)^(k+1) w_n^+ L^+  (mod w_n)
\\       n = 2k  :  theta_n == (-1)^(k+1) w_n^- L^-  (mod w_n)
\\ with w_n^+ = prod_{even m<=n} Phi_{p^m}(1+T), w_n^- = prod_{odd m<=n} Phi_{p^m}(1+T).
\\ Coefficients c_1..c_{K-1} are then determined mod p^ceil(n/2) (+) or p^(n/2) (-); c_0 exactly.

check(ok,msg) = if(!ok, error(msg));

\\ bins B[j+1] = sum of lambda(a/p^(n+1)) over units a with <a> = gamma^j (mod p^(n+1))
layerbins(M, phi, p, n) =
{
  my(m = p^(n+1), q = p^n, G = Mod(1+p, m), g = Mod(1, m), B = vector(q), t, seen = 0);
  my(teich = vector(p-1, i, Mod(i, m)^q));
  for (j = 0, q-1,
    t = 0;
    for (i = 1, p-1, t += mseval(M, phi, [oo, lift(g*teich[i])/m]); seen++);
    B[j+1] = t; g *= G);
  check(g == 1 && seen == eulerphi(m), "coverage");
  B;
}

\\ Phi_{p^m}(1+T) = sum_{i<p} (1+T)^(i p^(m-1)), exactly, mod T^K (never builds polcyclo)
phiser(p, m, K) = sum(i = 0, p-1, (1 + 'T + O('T^K))^(i*p^(m-1)));

\\ exact truncated series of prod Phi_{p^m}(1+T) over m in S, mod T^K
cycloprod(p, S, K) =
{
  my(P = 1 + O('T^K));
  for (i = 1, #S, P *= phiser(p, S[i], K));
  P;
}

\\ returns [sign, coefficient vector c_0..c_{K-1} (exact rationals), precision exponent]
signed_from_bins(B, p, n, K) =
{
  my(q = #B, Th = O('T^K), S, plus = n % 2, k, eps, W, L, prec);
  for (j = 0, q-1, if (B[j+1], Th += B[j+1] * (1 + 'T + O('T^K))^j));
  if (plus, k = (n-1)/2; S = select(m -> m%2==0, vector(n, i, i)); prec = (n+1)/2,
            k = n/2;     S = select(m -> m%2==1, vector(n, i, i)); prec = n/2);
  eps = (-1)^(k+1);
  W = cycloprod(p, S, K);
  L = eps * Th / W;
  [if(plus, "+", "-"), vector(K, i, polcoef(L, i-1, 'T)), prec];
}

show(name, p, R) =
{
  my(c = R[2], e = R[3]);
  print(name, " L^", R[1], " layer precision p^", e);
  for (i = 1, #c,
    my(v = if(c[i]==0, "inf", valuation(c[i], p)));
    print("  c", i-1, " = ", if(i==1, c[i], Mod(c[i], p^e)), "  v_p>=", if(c[i]==0 || valuation(c[i],p) >= e, e, v)));
}
