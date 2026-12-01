inertFrame(F,p,f,a,b)={
  my(E=ellinit([1,-1,1,-8109,-279017]),t=Mod('z,f),u=vector(5));
  u[1]=t;for(i=2,5,u[i]=u[i-1]^p);
  my(T=apply(n->decode(n,a,b)*t^0,F[5]),A=matrix(5,5,i,j,if(i==j,[0],apply(n->decode(n,u[i],u[j]),F[4]))));
  my(C=vector(5,i,matrix(5,5,j,k,if(i==j || j==k,1,if(i==k,0,chord(E,A[j,k],T,ellneg(E,A[i,j])))))));
  if(prod(i=1,5,prod(j=1,5,prod(k=1,5,if(i==k,1,C[i][j,k]))))==0,return([]));
  for(i=1,5,for(j=1,5,if(i!=j,my(k=1);while(k==i || k==j,k++);C[i][j,i]=C[i][j,k]*C[j][i,k])));
  [u,T,A,C[1]];
};

descendedChar(M,p)={
  my(V=Vec(charpoly(M,'x)));
  for(i=1,#V,if(poldegree(lift(V[i]),'z)>0,error("descent failed")));
  Pol(vector(#V,i,polcoef(lift(V[i]),0,'z)),'x)*Mod(1,p);
};

edgeWeights(u,v,A,T)=[u+v,u-v,u*v,u^2+v^2,u^2-v^2,u^2+u*v+v^2,(u-v)^2,1+u+v,A[1],A[2],1/(u-v),(T[2]-A[2])/(T[1]-A[1])];

sieve(F)={
  my(mask=vector(48,k,30),visits=vector(48),witness=vector(48,k,[]),places=List(),pcount=0);
  forprime(p=7,10000,
    if(2834%p==0 || prod(i=1,2,F[4][i][1]*F[5][i][1])%p==0,next);
    my(f=Polrev(F[1],'z)*Mod(1,p));if(!polisirreducible(f),next);
    my(aa=polrootsmod(Polrev(F[2]),p),bb=polrootsmod(Polrev(F[3]),p));if(#aa!=5 || #bb!=4,next);
    my(usable=0);
    for(ai=1,5,for(bi=1,4,
      my(a=aa[ai],b=bb[bi],frame=inertFrame(F,p,f,a,b));if(!#frame,next);
      usable=1;listput(places,[p,lift(a),lift(b)]);
      my(u=frame[1],T=frame[2],A=frame[3],C=frame[4]);
      my(W=matrix(5,5,i,j,if(i==j,0,edgeWeights(u[i],u[j],A[i,j],T))));
      for(k=1,48,if(!#witness[k],
        my(w=(k-1)\4+1,d=(k-1)%4+1,M=matrix(5,5,i,j,C[i,j]*if(i==j,[0,1,u[i],u[i]^2][d],W[i,j][w])));
        my(P=descendedChar(M,p),fac=factormod(P,p),ways=1);
        for(i=1,matsize(fac)[1],for(j=1,fac[i,2],ways=bitor(ways,shift(ways,poldegree(fac[i,1])))));
        mask[k]=bitand(mask[k],ways);visits[k]++;
        if(matsize(fac)[1]==1 && poldegree(fac[1,1])==5 && fac[1,2]==1,
          my(z=Mod('x,P));
          if(!polisirreducible(P) || z^(p^5)!=z || poldegree(gcd(P,lift(z^p-z)))!=0,error("Frobenius irreducibility check"));
          witness[k]=[p,lift(a),lift(b),lift(Vec(P))])));
      if(sum(k=1,48,#witness[k]>0)==48,break(2))));
    pcount+=usable;
    if(sum(k=1,48,#witness[k]>0)==48 || pcount==12,break));
  forstep(k=1,48,4,
    my(left=witness[k],right=witness[k+1]);if(!#left && !#right,next);
    if(left[1..3]!=right[1..3] || (subst(Pol(left[4]),'x,'x-1)-Pol(right[4]))*Mod(1,left[1])!=0,error("diagonal scalar shift")));
  [Vec(places),vector(48,k,[(k-1)\4+1,(k-1)%4+1,visits[k],select(d->bittest(mask[k],d),[1..4]),witness[k]])];
};
