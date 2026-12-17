\\ Arithmetic coordinate Y=sigma^(-1)-1. Connected coefficients.
mtpoly(M,f,r,m)={
  my(g=znprimroot(r),z=Mod(1,r),v=vector(m));
  if((r-1)%(2*m),error("quotient"));
  for(i=0,(r-3)/2,
    v[1+(-i)%m]+=2*mseval(M,f,[oo,lift(z)/r]);z*=g
  );
  v
}
tay(v)=Vecrev(subst(Polrev(v),x,1+x),#v);
smooth(E,P,l)={
  if(#P==1 || denominator(P[1])%l==0,return(1));
  my(a=Mod(P[1],l),b=Mod(P[2],l));
  (2*b+E.a1*a+E.a3!=0 || 3*a^2+2*E.a2*a+E.a4-E.a1*b!=0)
}
red(P,r)=if(#P==1 || denominator(P[1])%r==0,[0],P*Mod(1,r));
den(P)=if(#P==1,0,sqrtint(denominator(P[1])));
combine(E,V,u)={
  my(A=[0]);for(i=1,#V,A=elladd(E,A,ellmul(E,V[i],u[i])));A
}
tors(E)={
  my([t,c,U]=elltors(E),v=[[0]]);
  for(i=1,#c,my(w=v);for(j=1,c[i]-1,v=concat(v,apply(P->elladd(E,P,ellmul(E,U[i],j)),w))));
  v
}
\\ Classify components by pairwise differences of small representatives.
classid(E,bad,P,reps)={
  for(i=1,#reps,
    my(D=ellsub(E,P,reps[i]));
    if(vector(#bad,j,smooth(E,D,bad[j]))==vector(#bad,j,1),return(i))
  );0
}
classes(E,V,T)={
  my(G=ellglobalred(E),t=G[3],bad=G[4][,1],R=List([[0]]),L=matrix(t,if(#V==1,1,t)),W=vector(#T));
  for(i=1,t,for(j=1,matsize(L)[2],
    my(P=combine(E,V,[i-1,j-1]),k=classid(E,bad,P,R));
    if(!k,listput(R,P);k=#R);L[i,j]=k
  ));
  for(i=1,#T,W[i]=classid(E,bad,T[i],R));
  [L,W]
}
\\ Enumerate the image one generator at a time. A first collision
\\ produces the positive triangular relation for that generator.
kernelbasis(E,V,T,C,r)={
  my(F=ellinit(E[1..5],r),S=Map(),L=C[1],t=matsize(L)[1],n=#V,H=matid(n),b=0,K=0);
  my(P=red(V[1],r),Q=if(n==2,red(V[2],r),[0]),R=[0],X,d=0);
  while(!mapisdefined(S,[R,L[d%t+1,1]]),mapput(S,[R,L[d%t+1,1]],d);R=elladd(F,R,P);d++);
  H[1,1]=d;
  if(n==2,
    for(j=1,ellcard(F)*t,
      X=Q;
      if(mapisdefined(S,[Q,L[1,j%t+1]],&b),H[1,2]=-b;H[2,2]=j;break);
      for(i=0,d-1,mapput(S,[X,L[i%t+1,j%t+1]],i);X=elladd(F,X,P));
      Q=elladd(F,Q,red(V[2],r))
    )
  );
  if(#S!=matdet(H),error("kernel index"));
  for(i=1,#T,K+=mapisdefined(S,[red(T[i],r),C[2][i]]));
  if(n==2,H=H*qflll(H);if(matdet(H)<0,H[,1]=-H[,1]));
  [H,K]
}
pairing(E,P,B,r,m,V,T)={
  my(g=znprimroot(r),e=(r-1)/m,j0=-1);
  for(t=1,#T,for(i=1,#V,for(k=1,10,
    my(Z=elladd(E,ellmul(E,V[i],k),T[t]),U=elladd(E,Z,P),W=elladd(E,Z,B));
    my(a=den(U)*den(W),b=den(Z)*den(elladd(E,U,B)));
    if(a*b%r==0,next);
    my(j=znlog(Mod(a/b,r)^e,g^e,m));
    if(j0<0,j0=j,if(j!=j0,error("shift"));return(j))
  )));
  error("insufficient regular shifts")
}
check(E,V,T,C,r,m,obs)={
  my([H,K]=kernelbasis(E,V,T,C,r),n=#V,G=ellglobalred(E),B=vector(n,j,combine(E,V,H[,j])));
  for(j=1,n,if(red(B[j],r)!=[0] || classid(E,G[4][,1],B[j],[[0]])!=1,error("bad kernel")));
  my(D=matrix(n,n,i,j,pairing(E,V[i],B[j],r,m,V,T)),JA=(r+1-ellap(E,r))*G[3]/matdet(H),J=JA*K/#T);
  my(bare=(-J*matdet(D))%m,pred=bare/(#T*K)%m);
  if(type(J)!="t_INT" || pred!=(-JA*matdet(D)/#T^2)%m,error("index"));
  [K,J,matdet(H),H,D,bare,pred,obs,if(gcd(bare,m)==1,obs/bare%m,"-"),pred==obs]
}
