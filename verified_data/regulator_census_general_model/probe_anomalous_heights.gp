\\ RC-1 probe (< 90 s): valuations of the individual normalized heights H_U at anomalous primes (m = q),
\\ to back the claim that R_gamma (v = -2) arises after a two-order cancellation in the Gram determinant.
default(parisize,"1G");
{sigser(E, e, Nser) = my(t='t, z=ellformallog(E,Nser,t), om=deriv(z,t), x=ellformalpoint(E,Nser,t)[1], g, G1, G2);
  g = x - 1/z^2 + (E.b2-e)/12; G1 = intformal(g*om,t); G2 = intformal(G1*om,t); truncate(z*exp(-G2))/t;}
{H(E,q,U,n,S,K) = my(V = ellmul(E,U,n), d = sqrtint(denominator(V[1])), t = -V[1]/V[2], tp = t + O(q^K));
  2*(log(d/t + O(q^K)) - log(subst(S,'t,tp) + O(q^K)))/(n^2*log(1+q+O(q^K)));}
{
foreach([["389a1",[0,1,1,-2,0],[0,0],[1,0],859], ["563a1",[1,1,1,-15,16],[2,-2],[4,4],71], ["563a1",[1,1,1,-15,16],[2,-2],[4,4],223],
         ["433a1",[1,0,0,0,1],[0,1],[-1,1],541]], C,
  my(E = ellinit(C[2]), P = C[3], Q = C[4], q = C[5], K = 9, m, S, hP, hQ, hS, h12, R);
  m = q + 1 - ellap(E,q); S = sigser(E, E.b2 - 12*ellpadics2(E,q,K), 16);
  hP = H(E,q,P,m,S,K); hQ = H(E,q,Q,m,S,K); hS = H(E,q,elladd(E,P,Q),m,S,K); h12 = (hS-hP-hQ)/2;
  R = hP*hQ - h12^2;
  print(C[1], " q=", q, " m=", m, ": v(H_P), v(H_Q), v(H_{P+Q}), v(<P,Q>) = ", [valuation(hP,q), valuation(hQ,q), valuation(hS,q), valuation(h12,q)],
        "  v(H_P H_Q) = ", valuation(hP*hQ,q), "  v(R_gamma) = ", valuation(R,q));
);
}
