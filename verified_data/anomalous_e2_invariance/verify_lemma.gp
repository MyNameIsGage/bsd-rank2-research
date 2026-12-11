\\ RC-2: numerical checks of the anomalous E_2-invariance lemma (synthesis/anomalous_e2_invariance.md).
\\
\\ Normalization (as in RC-1 / paper Sec. 6): for W in E(Q) with W in E_1(Q_q) and W in E^0(Q_l) for all l,
\\   H(W) = (2/L) log_q( d_W / sigma_E2(t_W) ),  L = log_q(1+q),  t = -x/y,
\\ and H(U) = H(nU)/n^2 for n = lcm(m, lcm c_l). G = Gram matrix of <U,V> = (H(U+V)-H(U)-H(V))/2,
\\ R_gamma = det G  (= ellpadicregulator / L^2, checked in RC-1).
\\ sigma_E2 is the full Mazur-Tate series for the value E2 of Katz's E_2 (c = s2 = (b2 - E2)/12).
\\
\\ Lemma under test, for good ordinary q >= 5 and Delta in Z_q:
\\  (1) H_{E2+Delta}(U) - H_{E2}(U) = -(Delta/(12L)) lambda(U)^2,  lambda(U) = log_E(nU)/n   (rank-one shift)
\\  (2) R(E2+Delta) - R(E2) = -(Delta/(12L)) * Lambda^T adj(G) Lambda   EXACTLY (R affine in E2)
\\  (3) Q := Lambda^T adj(G) Lambda in Z_q if q | m;  in q^2 Z_q if q does not divide m
\\  (4) q^2 G is q-integral with q^2 G == a * Lambda Lambda^T (mod q) (rank <= 1, aligned with lambda)
\\  (5) consequently v(R) >= -2, and R mod Z_q depends only on E2 mod q.
\\ Usage: gp -q verify_lemma.gp > verify_lemma.log
default(parisize, "2G");
default(parisizemax, "6G");

{CASES = [
 ["389a1",  [0,1,1,-2,0],     [[0,0],[1,0]],            [859, 7]],
 ["433a1",  [1,0,0,0,1],      [[0,1],[-1,1]],           [5, 541, 13, 11]],
 ["446d1",  [1,-1,0,-4,4],    [[2,0],[1,0]],            [5, 17, 7, 11]],
 ["563a1",  [1,1,1,-15,16],   [[2,-2],[4,4]],           [5, 71, 223, 13]],
 ["571b1",  [0,1,1,-4,2],     [[1,0],[0,1]],            [1993, 7]],
 ["643a1",  [1,0,0,-4,3],     [[1,0],[2,1]],            [971, 7]],
 ["5077a1", [0,0,1,-7,6],     [[-2,3],[-1,3],[0,2]],    [5, 887, 7]]];}

K = 12;     \\ q-adic working precision
NS = 18;    \\ sigma / log series length (error O(t^NS), v(t) >= 1)

{sigser(E, e2, N) = my(t='t, z=ellformallog(E,N,t), om=deriv(z,t), x=ellformalpoint(E,N,t)[1], g, G1, G2);
  g = x - 1/z^2 + (E.b2 - e2)/12; G1 = intformal(g*om,t); G2 = intformal(G1*om,t); truncate(z*exp(-G2));}

\\ exact nU, reduced once to q-adic data [log(d/t), t]
{ptdata(E, q, U, n) = my(V = ellmul(E,U,n), d, t);  \\ K is a global constant
  if(V == [0], error("nU = O"));
  d = sqrtint(denominator(V[1])); t = -V[1]/V[2];
  [log(d/t + O(q^K)), t + O(q^K)];}

\\ H(U) for all needed points, given the precomputed data and a sigma series S (in t)
Hval(D, S, n, L, q) = 2*(D[1] - log(subst(S,'t,D[2])/D[2] + O(q^K)))/(n^2*L);

{gram(E, q, B, PD, S, n, L) = my(r = #B, h = vector(r), G = matrix(r,r));
  for(i=1,r, h[i] = Hval(PD[i][i], S, n, L, q));
  for(i=1,r, G[i,i] = h[i]; for(j=i+1,r, G[i,j] = (Hval(PD[i][j], S, n, L, q) - h[i] - h[j])/2; G[j,i] = G[i,j]));
  G;}

\\ rank over F_q of a q-integral matrix
rkmod(A, q) = matrank(matrix(#A, #A, i, j, Mod(truncate(A[i,j] + O(q)), q)));

{
print("RC-2 verify_lemma.gp  ", version(), "   K = ", K, "  NS = ", NS);
tally = List();
foreach(CASES, C,
  my(name = C[1], E = ellinit(C[2]), B = C[3], r = #C[3], G0 = ellglobalred(E), cexp);
  cexp = lcm(vector(#G0[5], k, G0[5][k][4]));
  print("\n=== ", name, "  rank ", r, "  N = ", G0[1], "  Tamagawa lcm = ", cexp, "  torsion = ", elltors(E)[1]);
  foreach(C[4], q,
    my(ap = ellap(E,q), m = q + 1 - ap, n, L, s2, e0, S0, PD, G, R, Lam, Q, a, ok = 1, anom, Eq, idx, logser);
    if(G0[1] % q == 0 || ap % q == 0, print("  q=", q, " skipped (bad or supersingular)"); next);
    anom = (m % q == 0);
    n = lcm(m, cexp); L = log(1 + q + O(q^K));
    s2 = ellpadics2(E, q, K); e0 = E.b2 - 12*s2;
    \\ exact multiples nU for U = B[i] + B[j] (i <= j)
    PD = vector(r, i, vector(r, j, if(j < i, 0, ptdata(E, q, if(i == j, B[i], elladd(E, B[i], B[j])), n))));
    logser = ellformallog(E, NS, 't);
    Lam = vector(r, i, subst(truncate(logser), 't, PD[i][i][2])/n)~;      \\ lambda(B_i) = log_E(n B_i)/n
    S0 = sigser(E, e0, NS);
    G = gram(E, q, B, PD, S0, n, L); R = matdet(G);
    Q = Lam~ * matadjoint(G) * Lam;
    \\ index of the E_1 sublattice: does some generator have q | order in E(F_q)?
    Eq = ellinit(C[2], q);
    idx = vecmax(vector(r, i, valuation(ellorder(Eq, [Mod(B[i][1],q), Mod(B[i][2],q)]), q)));
    print("  q=", q, " a_q=", ap, " m=", m, " n=", n, if(anom, "  [q | m]", "  [q does not divide m]"),
          "  index exponent of E_1-sublattice = ", idx);
    print("    v(R)=", valuation(R,q), "   min v(G_ij)=", vecmin(vector(r^2, k, valuation(G[(k-1)%r+1, (k-1)\r+1], q))),
          "   v(lambda_i)=", vector(r, i, valuation(Lam[i], q)), "   v(Q)=", valuation(Q, q));
    \\ (4) leading part rank and alignment with lambda
    if(anom,
      my(A = q^2*G, rk = rkmod(A, q), j0 = 0, al = "n/a");
      for(j = 1, r, if(valuation(Lam[j], q) == 0, j0 = j; break));
      if(j0, a = A[j0,j0]/Lam[j0]^2;
             al = (vecmin(vector(r^2, k, my(i1=(k-1)%r+1, i2=(k-1)\r+1); valuation(A[i1,i2] - a*Lam[i1]*Lam[i2], q))) >= 1));
      print("    (4) q^2 G integral: ", vecmin(vector(r^2,k,valuation(A[(k-1)%r+1,(k-1)\r+1],q))) >= 0,
            "   rank(q^2 G mod q) = ", rk, "   q^2 G == a*Lambda*Lambda^T mod q: ", al));
    \\ (1),(2),(3): shifts Delta
    my(dl = [q, 2*q, 3*q + 7*q^2, q^2, 1, 1 + q], worst2 = oo, worst1 = oo, vb = 1);
    foreach(dl, Dt,
      my(S1 = sigser(E, e0 + Dt, NS), G1 = gram(E, q, B, PD, S1, n, L), R1 = matdet(G1), pred, dH, v);
      pred = -(Dt/(12*L))*Q;
      worst2 = min(worst2, valuation(R1 - R - pred, q) - valuation(R,q));
      dH = Hval(PD[1][1], S1, n, L, q) - Hval(PD[1][1], S0, n, L, q) + (Dt/(12*L))*Lam[1]^2;
      worst1 = min(worst1, valuation(dH, q));
      v = valuation(R1 - R, q);
      if(anom, if(v < valuation(Dt,q) - 1, vb = 0), if(v < valuation(Dt,q) + 1, vb = 0));
      print("    Delta=", Dt, ": v(R(E2+Delta)-R(E2)) = ", v, "   bound ", if(anom, valuation(Dt,q)-1, valuation(Dt,q)+1)));
    print("    (1) rank-one shift: v(residual H) >= ", worst1, "   (2) affinity: v(residual R) - v(R) >= ", worst2,
          "   (3)+(5) valuation bound holds for all Delta: ", vb);
    \\ (5) digits: R mod Z_q over all second digits of E2 (scan d = 0..min(q-1,40))
    my(neg = List());
    for(dg = 0, min(q-1, 40), my(Rd = matdet(gram(E, q, B, PD, sigser(E, e0 + dg*q, NS), n, L)));
      listput(neg, truncate(Rd + O(q^0))));     \\ the part of R with negative valuation
    print("    (5) R mod Z_q over second digits 0..", min(q-1,40), " of E2: ", #Set(Vec(neg)), " distinct value(s)",
          "   [v(R) = ", valuation(R,q), "]");
    listput(tally, [name, q, anom, valuation(R,q), idx, valuation(Q,q), vb, worst2, #Set(Vec(neg))])));
print("\nTALLY [curve, q, q|m, v(R), index exp, v(Q), bound ok, affinity margin, #distinct R mod Z_q]:");
foreach(tally, t, print("  ", t));
}
quit;
