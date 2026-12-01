factorBounded(n)={
  my(F=factor(abs(n),10^5));
  vector(matsize(F)[1],i,[F[i,1],F[i,2],isprime(F[i,1])]);
};
support()={
  my(P=Polrev(field,'y),nf=nfinit(P),Y=Mod('y,P),c=subst(Polrev(value[2],'y),'y,Y)/value[1]);
  my(d=denominator(nfalgtobasis(nf,c)),N=nfeltnorm(nf,c),I=nfeltnorm(nf,d*c));
  if(I!=d^60*N || denominator(I)!=1,error("integral norm"));
  [d,N==0,numerator(N),denominator(N),factorBounded(d),factorBounded(numerator(N)),factorBounded(denominator(N))];
};
obstructions(p)={
  my(H=polrootsmod(Polrev(hpoly),p),A=polrootsmod(Polrev(apoly),p),f=Polrev(fpoly,'x));
  if(#H!=12 || #A!=5,error("incomplete split"));
  my(C=matrix(12,5,i,j,sum(k=1,5,A[j]^(k-1)*subst(Polrev(coeff[k][2]),'x,H[i])/coeff[k][1])));
  my(rect=[],shift=[],nontriv=0,rootless=0);
  for(i=1,12,for(j=1,5,
    my(c=C[i,j],v=C[1,1]*c/(C[1,j]*C[i,1]),u=v^((p-1)/5));
    if(u!=1,nontriv++;if(!#rect,rect=lift([H[1],H[i],A[1],A[j],C[1,1],C[1,j],C[i,1],c,v,u])));
    my(F=Mod(1,p)*f+c);
    if(poldegree(gcd(F,lift(Mod('x,F)^p)-'x))==0,rootless++;if(!#shift,shift=lift([H[i],A[j],c])))));
  if(!#rect || !#shift,error("no obstruction"));
  [p,nontriv,rect,rootless,shift];
};
