decode(n,u,v)=sum(j=0,3,sum(i=0,4,n[2][1+i+5*j]*u^i*v^j))/n[1];

chord(E,A,T,W)={
  if(#W==1 || A[1]==T[1],return(0));
  my(S=elladd(E,A,T),m=(T[2]-A[2])/(T[1]-A[1]));
  if(#S==1 || W[1]==S[1],return(0));
  (m*(W[1]-A[1])+A[2]-W[2])/(W[1]-S[1]);
};

fiber(F,p,u,a,b) = {
  my(E=ellinit([1,-1,1,-8109,-279017],p),T=apply(n->decode(n,a,b),F[5]));
  my(O=vector(5,i,if(i==1,[0],apply(n->decode(n,u[1],u[i]),F[4]))));
  my(A=matrix(5,5,i,j,if(i==j,[0],apply(n->decode(n,u[i],u[j]),F[4]))));
  if(!ellisoncurve(E,T) || #T==1,error("invalid input"));
  for(i=1,5,for(j=1,5,if(A[i,j]!=ellsub(E,O[j],O[i]),error("chord orientation"))));
  my(C=vector(5,i,matrix(5,5,j,k,if(i==j || j==k,1,if(i==k,0,chord(E,A[j,k],T,ellneg(E,A[i,j])))))));
  for(i=1,5,for(j=1,5,for(k=1,5,if(i!=k && !C[i][j,k],return(0)))));
  for(i=1,5,for(j=1,5,if(i!=j,my(k=1);while(k==i || k==j,k++);C[i][j,i]=C[i][j,k]*C[j][i,k])));
  my(W=[0],G);
  for(x0=0,p-1,my(yS=ellordinate(E,Mod(x0,p)));if(!#yS,next);
    my(Q=[Mod(x0,p),yS[1]]);
    my(G0=matrix(5,5,i,j,if(i==j,1,chord(E,A[i,j],T,ellsub(E,Q,O[i])))));
    if(prod(i=1,5,prod(j=1,5,G0[i,j]))!=0,W=Q;G=G0;break));
  if(#W==1,error("missing evaluation point"));
  for(i=1,5,for(j=1,5,for(k=1,5,
    if(G[i,j]*G[j,k]!=C[i][j,k]*G[i,k],error("wrong constant ",[i,j,k]));
    for(h=1,5,if(C[i][j,k]*C[i][k,h]!=C[i][j,h]*C[j][k,h],error("cocycle"))))));
  my(M=C[1]*Mod(1,p),r=matrank(M),P=charpoly(M),v=polrootsmod(P,p),minr=r);
  for(i=1,#v,minr=min(minr,matrank(M-v[i]*matid(5))));
  my(fa=factormod(P,p));
  [p,lift(Vec(u)),lift([a,b]),lift(W),125,625,r,minr,lift(Vec(P)),polisirreducible(P),lift(Vec(v)),vector(matsize(fa)[1],i,[poldegree(fa[i,1]),fa[i,2]])];
};

probe(F)={
  my(out=List(),S='s);
  if(lift(Mod(-(4+3*S+2*S^2+S^3)-(S-1)*(2+3*S+3*S^2+2*S^3),1+S+S^2+S^3+S^4))!=0,error("group ring"));
  forprime(p=7,400000,
    if(2834%p==0 || prod(i=1,2,F[4][i][1]*F[5][i][1])%p==0,next);
    my(u=polrootsmod(Polrev(F[1]),p));if(#u!=5,next);
    my(a=polrootsmod(Polrev(F[2]),p));if(#a!=5,next);
    my(b=polrootsmod(Polrev(F[3]),p));if(#b!=4,next);
    my(row=fiber(F,p,u,a[1],b[1]));
    if(type(row)=="t_VEC",listput(out,row));
    if(#out>=2 && sum(i=1,#out,out[i][10]),break);
    if(#out==40,break));
  if(#out<2,error("no two suitable primes"));Vec(out);
};
