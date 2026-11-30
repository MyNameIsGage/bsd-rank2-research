\\ PARI's second-kind and holomorphic de Rham height matrices.
ures(x,p,k)={
  if(padicprec(x,p)<k || valuation(x,p)<0,error("unresolved residue at ",p));
  lift(Mod(lift(x),p^k))
};
projected(E,P,p,e2,anom)={
  my(H=ellpadicheightmatrix(E,p,5,P),L=log(1+p+O(p^10)));
  my(k=if(anom,3,2), t=if(anom,p^2,1),s=(4-e2)/12);
  my(F=t*H[1]/L,G=t*H[2]/L,D=F-s*G);
  my(R=matdet(D),d1=D[1,1]*G[2,2]+D[2,2]*G[1,1]-2*D[1,2]*G[1,2]);
  \\ s agrees with the true splitting modulo p. Bound both terms of the determinant perturbation.
  if(valuation(p*d1,p)<k || valuation(p^2*matdet(G),p)<k,error("slope precision at ",p));
  \\ For the zero/nonzero screen, test every integral splitting without specifying a Katz digit.
  my(k0=if(anom,3,1),b=F[1,1]*G[2,2]+F[2,2]*G[1,1]-2*F[1,2]*G[1,2]);
  if(valuation(b,p)<k0 || valuation(matdet(G),p)<k0 || ures(matdet(F),p,k0)!=ures(R,p,k0),
     error("slope-free determinant screen at ",p));
  if(!anom && vecmin(apply(x->valuation(p*x,p),Vec(Vec(G)[1])))<k,error("first height precision"));
  if(!anom && vecmin(apply(x->valuation(p*x,p),Vec(Vec(G)[2])))<k,error("second height precision"));
  my(A=apply(x->ures(x,p,k),[D[1,1],D[2,2],D[1,1]+D[2,2]+2*D[1,2]]));
  print([p,A,ures(R,p,k)]);
};
canonical(E,P,p)={
  my(n=4,R,v,k,e,s);
  while(1,
    R=ellpadicregulator(E,p,n,P)/log(1+p+O(p^(n+8)))^2;
    v=valuation(R,p);k=padicprec(R,p)-v;
    if(k>=2,break);n+=2;if(n>12,error("inconclusive canonical height at ",p))
  );
  s=ellpadics2(E,p,2); e=4-12*s;
  print([p,v,ures(R/p^v,p,2),padicprec(R,p),ures(e,p,1)])
};
