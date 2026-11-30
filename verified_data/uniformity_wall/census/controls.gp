\\ All p-adic attributes use v_p(p)=1. No analytic coefficient enters a height.
det_two(M)=M[1,1]*M[2,2]-M[1,2]*M[2,1];
digit(x,p)={
  my(v=valuation(x,p),k=min(2,padicprec(x,p)-v));
  if(k<1,error("inconclusive p-adic digit at ",p));
  [v,lift(Mod(lift(x/p^v),p^k)),k]
};
ordinary(E,P,p)={
  my(n=5,L=log(1+p+O(p^(n+6))),R=ellpadicregulator(E,p,n,P)/L^2);
  print([p,digit(R,p),padicprec(R,p)]);
};
supersingular(E,P,p)={
  my(n=6,L=log(1+p+O(p^(n+6))),FG=ellpadicheightmatrix(E,p,n,P));
  my(F=FG[1],G=FG[2],A=det_two(F)/L^2);
  my(B=(F[1,1]*G[2,2]+F[2,2]*G[1,1]-2*F[1,2]*G[1,2])/L^2);
  my(check=0);
  if(valuation(det_two(G)/L^2,p)<min(padicprec(A,p),padicprec(B,p)),
    error("logarithm outer-product test failed"));
  if(p==107 || p==599,
    my(H=ellpadicfrobenius(E,p,n),R=ellpadicregulator(E,p,n,P)/L^2);
    my(a=R[1]+H[1,1]*R[2],b=H[2,1]*R[2]);
    if(padicprec(a,p)<2 || padicprec(b,p)<3 || valuation(a-A,p)<2 || valuation(b-B,p)<3,
      error("Frobenius basis mismatch"));
    check=1
  );
  print([p,digit(A,p),digit(B,p),check]);
};
