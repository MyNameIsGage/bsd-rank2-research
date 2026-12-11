\\ Rank-3 p-adic regulator kernel for 5077a1 = [0,0,1,-7,6]  (a1 = a2 = 0, a3 = 1, b2 = 0).
\\
\\ Heights (Mazur-Stein-Tate normalization, as in RC-1/RC-2):  for an integral point U in E^0 everywhere,
\\   H(U) = (2/(n^2 L)) * log_q( d / sigma(t) ),  n = m = #E(F_q) (Tamagawa product 1), L = log_q(1+q),
\\ written in the completed parameter t' = -x/Y, Y = y + 1/2 (RC-1: sigma/t' = 1 + (2 b2 + e)/24 t'^2 + O(t'^4)).
\\ With x(nU) = A/d^2 and F = d^6 f(x) = A^3 + (b4/2) A d^4 + (b6/4) d^6   (f = x^3 + b2/4 x^2 + b4/2 x + b6/4):
\\   (d/t')^2 = F / A^2,     u := t'^2 = A^2 d^2 / F,
\\   log(d/sigma) = 1/2 log(F/A^2) - [ (e/24) u + C2 u^2 ] + O(u^3),   C2 = -35/12 for 5077a1 (sigma_tprime.log;
\\   the expansion is even in t' and linear in e).  The u^2 term is REQUIRED at anomalous primes: there R mod Z_q
\\   needs H mod q^2, i.e. log(d/sigma) mod q^5 (a first version without it got only the q^-2 digit, audit.log v1).
\\ Only A and d (mod q^K) are needed; they come from the elliptic divisibility sequence W_k = psi_k(U):
\\   d = W_n,  A = x W_n^2 - W_{n-1} W_{n+1}   (valid for integral U in E^0 at every prime; audited against PARI).
\\ e = E_2 mod q via the Cartier coefficient (RC-1):  e == b2 + 12 B/A_q,  A_q = [x^{q-1}] f^j, B = [x^{q-2}] f^j, j = (q-1)/2.
\\
\\ Precision: series error O(u^3) = O(q^6). Using e only mod q shifts G by a rank-one form along lambda (RC-2), so
\\   q not | m: R exact mod q^2;   q | m: R exact mod Z_q (q^-2 and q^-1 digits); a q | m prime with v(R) >= 0 needs PARI.

KCUR = [0,0,1,-7,6];
C2 = -35/12;   \\ [u^2] log(sigma/t') for 5077a1, from sigma_tprime.gp
\\ Polarization points (all integral): P1, P2, P3, P1+P2, P2+P3, P1-P3   (P1+P3 = (9/4,-15/8) is not integral)
PTS = [[-2,3], [-1,3], [0,2], [3,-4], [2,-1], [11,35]];

\\ signed psi_1..psi_5 at an integral point (exact integers)
{psi_init(E, U) = my(x = U[1], y = U[2], w2, w3, w4, w5);
  w2 = 2*y + E.a1*x + E.a3;
  w3 = 3*x^4 + E.b2*x^3 + 3*E.b4*x^2 + 3*E.b6*x + E.b8;
  w4 = w2*(2*x^6 + E.b2*x^5 + 5*E.b4*x^4 + 10*E.b6*x^3 + 10*E.b8*x^2 + (E.b2*E.b8 - E.b4*E.b6)*x + (E.b4*E.b8 - E.b6^2));
  w5 = w4*w2^3 - w3^3;
  [1, w2, w3, w4, w5];}

\\ EDS double-and-add mod M. Window w[i] = W_{k-4+i}, i = 1..8 (indices k-3 .. k+4). Returns [W_{n-1}, W_n, W_{n+1}].
{eds(Wi, n, M) = my(W = vector(5, i, Mod(Wi[i], M)), i2 = 1/W[2], w, b = binary(n), Wd, idx);
  \\ window at k = 1: W_{-2}, W_{-1}, W_0, W_1, ..., W_5
  w = [-W[2], -W[1], Mod(0,M), W[1], W[2], W[3], W[4], W[5]];
  for(s = 2, #b,
    \\ g(j) = W_{k+j}, j = -3..4  ->  w[j+4]
    my(g = (j) -> w[j+4], nw = vector(9));
    \\ nw[i] = W_{2k-4+i}, i = 1..9  (indices 2k-3 .. 2k+5)
    for(i = 1, 9,  \\ index 2k + r with r = i-4 in -3..5
      my(r = i - 4, h);
      if(r % 2 == 0, h = r/2;   \\ W_{2(k+h)} = (W_{k+h+2} W_{k+h} W_{k+h-1}^2 - W_{k+h} W_{k+h-2} W_{k+h+1}^2) / W_2
          nw[i] = (g(h+2)*g(h)*g(h-1)^2 - g(h)*g(h-2)*g(h+1)^2) * i2,
        h = (r-1)/2;              \\ W_{2(k+h)+1} = W_{k+h+2} W_{k+h}^3 - W_{k+h-1} W_{k+h+1}^3
          nw[i] = g(h+2)*g(h)^3 - g(h-1)*g(h+1)^3));
    w = if(b[s] == 0, nw[1..8], nw[2..9]));
  [w[3], w[4], w[5]];}

\\ e = E_2 mod q from the Cartier coefficients (b2 = 0 here but kept general); returns [e mod q, A_q mod q]
{cartier_e(E, q) = my(j = (q-1)/2, f = Mod(1,q)*('x^3 + E.b2/4*'x^2 + E.b4/2*'x + E.b6/4), g = lift(f^j), Aq, Bq);
  Aq = Mod(polcoef(g, q-1), q); Bq = Mod(polcoef(g, q-2), q);
  [lift(E.b2 + 12*Bq/Aq), lift(Aq)];}

\\ [log(F/A^2)/2, u] for nU, as q-adic numbers mod q^K, from the EDS; returns 0 if W_2(U) is not a q-unit
{ptlog(E, q, U, n, K) = my(Wi = psi_init(E, U), V, A, d, F);
  if(Wi[2] % q == 0, return(0));
  V = eds(Wi, n, q^K);
  d = lift(V[2]); A = lift(U[1]*V[2]^2 - V[1]*V[3]);
  F = A^3 + E.b2/4*A^2*d^2 + E.b4/2*A*d^4 + E.b6/4*d^6;
  [log(F/A^2 + O(q^K))/2, A^2*d^2/F + O(q^K)];}

\\ Gram matrix and regulator from e (any lift); returns [R, G] or 0 on a degenerate point
{kreg(E, q, e, K) = my(m = q + 1 - ellap(E, q), n = m, L = log(1 + q + O(q^K)), H = vector(6), D);
  for(i = 1, 6, D = ptlog(E, q, PTS[i], n, K); if(D == 0, return(0));
    H[i] = 2*(D[1] - (e/24*D[2] + C2*D[2]^2)) / (n^2 * L));
  my(G = matrix(3, 3));
  G[1,1] = H[1]; G[2,2] = H[2]; G[3,3] = H[3];
  G[1,2] = G[2,1] = (H[4] - H[1] - H[2])/2;
  G[2,3] = G[3,2] = (H[5] - H[2] - H[3])/2;
  G[1,3] = G[3,1] = (H[1] + H[3] - H[6])/2;
  [matdet(G), G];}
