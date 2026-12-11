\\ RC-3 probe: what PARI's p-adic height routines return (needed to audit the kernel correctly).
\\ Hypotheses (falsifiable):
\\  (H1) component 1 of ellpadicheight / ellpadicheightmatrix is the MST height for E_2 = b2 (i.e. s2 = 0);
\\  (H2) component 2 equals -lambda(U)^2 (lambda = log_E), so it is the RC-2 rank-one direction;
\\  (H3) ellpadicregulator = det(M1 - s2*M2) / L^r, i.e. the regulator at the unit-root E_2 = b2 - 12 s2.
default(parisize,"2G"); default(parisizemax,"6G");
{sigser(E, e2, N) = my(t='t, z=ellformallog(E,N,t), om=deriv(z,t), x=ellformalpoint(E,N,t)[1], g, G1, G2);
  g = x - 1/z^2 + (E.b2 - e2)/12; G1 = intformal(g*om,t); G2 = intformal(G1*om,t); truncate(z*exp(-G2));}
\\ full-series MST height of U for E_2 = e (point is in E^0 everywhere, Tamagawa products are 1 for these curves)
{Hmst(E, q, U, e, K) = my(L = log(1+q+O(q^K)), n = q+1-ellap(E,q), V = ellmul(E,U,n), d = sqrtint(denominator(V[1])), t = -V[1]/V[2] + O(q^K), S = sigser(E, e, 14));
  2*(log(d/t) - log(subst(S,'t,t)/t))/(n^2*L);}
{lam(E, q, U, K) = my(n = q+1-ellap(E,q), V = ellmul(E,U,n)); subst(truncate(ellformallog(E,14,'t)),'t, -V[1]/V[2] + O(q^K))/n;}
{foreach([["5077a1",[0,0,1,-7,6],[[-2,3],[-1,3],[0,2]]],["389a1",[0,1,1,-2,0],[[0,0],[1,0]]],["433a1",[1,0,0,0,1],[[0,1],[-1,1]]]], C,
  my(E = ellinit(C[2]), B = C[3], r = #B);
  foreach(if(C[1]=="5077a1", [11,13,17,887], if(C[1]=="389a1", [7,13,859], [7,13,541])), q,
    my(K = 10, L = log(1+q+O(q^K)), s2 = ellpadics2(E,q,K), MM = ellpadicheightmatrix(E,q,K,B), h1, h2, l, RP);
    h1 = vecmin(vector(r, i, valuation(MM[1][i,i]/L - Hmst(E,q,B[i],E.b2,K), q)));
    l = vector(r, i, lam(E,q,B[i],K));
    h2 = vecmin(concat(vector(r, i, vector(r, j, valuation(MM[2][i,j] + l[i]*l[j], q)))));
    RP = ellpadicregulator(E,q,K,B);
    print(C[1], " q=", q, ":  (H1) min v(M1_ii/L - H_{e=b2}) = ", h1, "   (H2) min v(M2 + lambda lambda^T) = ", h2,
          "   (H3) v(ellpadicregulator - det(M1 - s2 M2)) - v(reg) = ", valuation(RP - matdet(MM[1] - s2*MM[2]), q) - valuation(RP, q))));}
quit;
