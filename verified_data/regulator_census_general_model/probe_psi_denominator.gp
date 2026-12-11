\\ RC-1 exploratory probe (bounded < 90 s).
\\ Hypothesis: for an integral point U on a minimal model, |psi_n(U)| = d(nU) for all n iff U reduces
\\ nonsingularly at every bad prime (Ayad). On 446d1, P=(2,0) and P+Q=(3,-3)?? reduce singularly at 2, so
\\ psi_n(P)/d(nP) should be a nontrivial power of 2 and an EDS-denominator census kernel would be wrong
\\ there at EVERY q unless U is first replaced by 2U (which lies in E^0(Q_2)).
default(parisize,"200M");
\\ psi_n(U): PARI elldivpol(E,n) is psi_n for odd n and psi_n*(2y+a1x+a3) for even n (elldivpol(E,2) = psi_2^2)
psin(E,n,U) = my(v = subst(elldivpol(E,n),'x,U[1])); if(n%2, v, v/(2*U[2]+E.a1*U[1]+E.a3));
{
foreach([["446d1",[1,-1,0,-4,4],[[2,0],[1,0]]],["389a1",[0,1,1,-2,0],[[0,0],[1,0]]],["643a1",[1,0,0,-4,3],[[1,0],[2,1]]]], C,
  E = ellinit(C[2]); P = C[3][1]; Q = C[3][2]; S = elladd(E,P,Q);
  print(C[1], "  P+Q = ", S);
  foreach([["P",P],["Q",Q],["P+Q",S],["2P",ellmul(E,P,2)],["2(P+Q)",ellmul(E,S,2)]], W,
    my(U = W[2], r = vector(12));
    if(denominator(U[1]) != 1, print("   ", W[1], " not integral; skipped"); next);
    for(n = 1, 12, my(V = ellmul(E,U,n)); if(V == [0], r[n] = "O"; next);
      my(d = sqrtint(denominator(V[1])));
      r[n] = abs(psin(E,n,U))/d);
    print("   ", W[1], " = ", U, "   psi_n(U)/d(nU), n=1..12: ", r)));
}
