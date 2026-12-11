\\ RC-1 probe (< 90 s): on 446d1 use base points P' = 2P, Q' = Q, P'+Q' = 2P+Q (all in E^0(Q_2)),
\\ take d = |psi_n(U)| * den(U)^(n^2) (EDS denominator, den(U)^2 = denominator of x(U), as a division-polynomial census kernel would) and check
\\ R_gamma(P,Q) = R_gamma(2P,Q)/4 against PARI, versus the uncorrected basis (P,Q) with d = |psi_n|.
default(parisize,"400M");
psin(E,n,U) = my(v = subst(elldivpol(E,n),'x,U[1])); if(n%2, v, v/(2*U[2]+E.a1*U[1]+E.a3));
{sg(E,t,e) = my(a1=E.a1,a2=E.a2,a3=E.a3); 1 + a1/2*t + (8*(a1^2+a2)+e)/24*t^2 + ((a1^3+2*a1*a2+2*a3)/4 + a1*e/16)*t^3;}
{hE(E,q,U,n,e,K) = my(V = ellmul(E,U,n), d = abs(psin(E,n,U))*sqrtint(denominator(U[1]))^(n^2), t = -V[1]/V[2], tp = t + O(q^K), L = log(1+q+O(q^K)));
  2*log(d/(tp*sg(E,tp,e)))/(n^2*L);}
{regE(E,q,P,Q,n,e,K) = my(a = hE(E,q,P,n,e,K), b = hE(E,q,Q,n,e,K), c = hE(E,q,elladd(E,P,Q),n,e,K)); a*b - (c-a-b)^2/4;}
cart(E,q) = my(F = (Mod(1,q)*('x^3 + E.b2/4*'x^2 + E.b4/2*'x + E.b6/4))^((q-1)/2)); lift(Mod(E.b2,q) + 12*Mod(polcoef(F,q-2),q)/polcoef(F,q-1));
{
E = ellinit([1,-1,0,-4,4]); P = [2,0]; Q = [1,0]; P2 = ellmul(E,P,2);
print("2P = ", P2, "  2P+Q = ", elladd(E,P2,Q), "  integral: ", denominator(elladd(E,P2,Q)[1]) == 1);
okc = 0; oku = 0; tot = 0;
forprime(q = 5, 120, if(q == 223, next); my(ap = ellap(E,q), m, e, K = 7, L, RP, Rc, Ru);
  if(ap % q == 0, next); m = q + 1 - ap; if(m % q == 0, next);
  e = cart(E,q); L = log(1+q+O(q^K)); RP = ellpadicregulator(E,q,K,[P,Q])/L^2;
  Rc = regE(E,q,P2,Q,m,e,K)/4;          \\ corrected basis, EDS denominators, n = m
  Ru = regE(E,q,P,Q,m,e,K);             \\ uncorrected basis, EDS denominators, n = m
  tot++; if(valuation(Rc-RP,q) >= 2, okc++); if(valuation(Ru-RP,q) >= 2, oku++);
  if(q < 40, print("  q=",q," m=",m," v(RP)=",valuation(RP,q)," corrected v(R-RP)=",valuation(Rc-RP,q)," uncorrected v(R-RP)=",valuation(Ru-RP,q))));
print("446d1, good ordinary non-anomalous q < 120: corrected basis (2P,Q) agrees mod q^2 at ", okc, "/", tot,
      "; uncorrected (P,Q) with psi_n denominators agrees at ", oku, "/", tot);
}
