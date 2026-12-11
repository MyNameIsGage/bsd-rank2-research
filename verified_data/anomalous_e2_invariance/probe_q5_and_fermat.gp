\\ RC-2 side probes (< 90 s).
\\ (a) Hypothesis: m = 2q forces q = 5, a_5 = -4; check j(E) mod 5 on the curves where it occurs.
\\ (b) Hypothesis: for W in E_1(Q_q) (and E^0 everywhere), H(W) == log_q(A_W)/L (mod q), A_W = numerator of x(W):
\\     E_2-free. Follows from A = u^2 (1 - a1 t - a2 t^2 - ...) with u = d/t.
default(parisize,"1G");
{foreach([["433a1",[1,0,0,0,1]],["446d1",[1,-1,0,-4,4]],["563a1",[1,1,1,-15,16]],["5077a1",[0,0,1,-7,6]],["389a1",[0,1,1,-2,0]]], C,
  my(E = ellinit(C[2])); print("(a) ", C[1], ": a_5 = ", ellap(E,5), "  j mod 5 = ", Mod(E.j,5), "  #E(F_5) = ", 6-ellap(E,5),
     "  group = ", ellgroup(E,5)));}
{sigser(E, e2, N) = my(t='t, z=ellformallog(E,N,t), om=deriv(z,t), x=ellformalpoint(E,N,t)[1], g, G1, G2);
  g = x - 1/z^2 + (E.b2 - e2)/12; G1 = intformal(g*om,t); G2 = intformal(G1*om,t); truncate(z*exp(-G2));}
{foreach([["446d1",[1,-1,0,-4,4],[[2,0],[1,0]],[5,17,7]],["563a1",[1,1,1,-15,16],[[2,-2],[4,4]],[5,71,13]],["5077a1",[0,0,1,-7,6],[[-2,3],[-1,3],[0,2]],[5,7]]], C,
  my(E = ellinit(C[2]), cexp = lcm(vector(#ellglobalred(E)[5], k, ellglobalred(E)[5][k][4])));
  foreach(C[4], q, my(K = 8, m = q + 1 - ellap(E,q), n = lcm(m,cexp), L = log(1+q+O(q^K)), S = sigser(E, E.b2 - 12*ellpadics2(E,q,K), 16), worst = oo);
    foreach(C[3], U, my(V = ellmul(E,U,n), d = sqrtint(denominator(V[1])), A = numerator(V[1]), t = -V[1]/V[2], tp = t + O(q^K), H, F);
      H = 2*(log(d/t + O(q^K)) - log(subst(S,'t,tp)/tp + O(q^K)))/L;
      F = log(A + O(q^K))/L;
      worst = min(worst, valuation(H - F, q)));
    print("(b) ", C[1], " q=", q, ": min v(H(nU) - log_q(A_nU)/L) over generators = ", worst, "  (claim: >= 1)")));}
quit;
