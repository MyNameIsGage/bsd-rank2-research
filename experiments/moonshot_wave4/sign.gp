\\ Direct image enumeration. Keep a preimage for each (good point, bad component).
\\ In the selected examples test every nontrivial component simultaneously.
setrand(1);
den(P)=if(#P==1,0,sqrtint(denominator(P[1])));
smooth(E,P,p)={
  if(den(P)%p==0,return(1));
  my(x=Mod(P[1],p),y=Mod(P[2],p));
  return((2*y+E.a1*x+E.a3)!=0 || (3*x^2+2*E.a2*x+E.a4-E.a1*y)!=0)
};
identity(E,P,bad)={
  for(i=1,#bad,if(!smooth(E,P,bad[i]),return(0)));
  1
};
lin(E,V,u)={
  my(B=[0]);
  for(i=1,#V,if(u[i],B=elladd(E,B,ellmul(E,V[i],u[i]))));
  B
};
ratios(E,P,B,Z,r)={
  my(W=elladd(E,Z,P),X=elladd(E,Z,B),Y=elladd(E,W,B));
  if((den(W)*den(X)*den(Y)*den(Z))%r==0,return(0));
  lift(Mod(den(W)*den(X),r)/(den(Y)*den(Z)))
};
measure(model,P,q,r,g)={
  my(E=ellinit(model),A=ellinit(model,r),G=ellglobalred(E),m=G[3],t=elltors(E),d=#P,n=ellcard(A));
  my(bad=select(p->elllocalred(E,p)[4]>1,Vec(G[4][,1])));
  if(!isprime(r) || (r-1)%q || !vecmin(ellisoncurve(E,P)),error("local"));
  if(znorder(Mod(g,r))!=r-1 || G[1]%r==0,error("bad generator"));
  my(V=concat(t[3],P),l=#V,F=vector(l,i,Mod(1,r)*V[i]),U=matrix(l,l),I=matid(l));
  my(classes=List([[0]]),cache=Map(),image=Map(),reps=List([vector(l)~]));
  mapput(image,[[0],1],vector(l)~);
  for(i=1,l,
    my(k=0,old=#reps,hit=0);
    while(!hit,
      k++;
      if(k>n*m,error("no order"));
      for(j=1,old,
        my(u=reps[j]+k*I[,i],red=lift(lin(A,F,u)),a=u%m,idx=1,z);
        if(m>1 && !mapisdefined(cache,a,&idx),
          my(R=lin(E,V,a)); idx=0;
          for(h=1,#classes,if(identity(E,ellsub(E,R,classes[h]),bad),idx=h;break));
          if(!idx,listput(classes,R);idx=#classes);
          if(idx>m,error("component overflow"));
          mapput(cache,a,idx)
        );
        my(key=[red,idx]);
        if(mapisdefined(image,key,&z),
          if(j!=1,error("unexpected collision"));
          U[,i]=u-z; hit=1; break
        );
        mapput(image,key,u);listput(reps,u)
      )
    )
  );
  if(matdet(U)!=#reps || (n*m)%#reps,error("index"));
  my(J=n*m/#reps,W=U[,l-d+1..l],K=W[l-d+1..l,],S=qflll(K));
  if(matdet(S)<0,S[,1]=-S[,1]);
  W=W*S;
  if(matdet(W[l-d+1..l,])*t[1]!=#reps,error("orientation"));
  my(B=vector(d,j,lin(E,V,W[,j])));
  for(j=1,d,if(den(B[j])%r!=0 || (m>1 && !identity(E,B[j],bad)),error("kernel")));
  my(H,logbase=Mod(g,r)^((r-1)/q),trials=0);
  for(k=1,24,
    my(Z=lin(E,P,vector(d,i,k+i^2)),A0=matrix(d,d,i,j,ratios(E,P[i],B[j],Z,r)));
    if(prod(i=1,d,prod(j=1,d,A0[i,j]))==0,next);
    my(D=matrix(d,d,i,j,znlog(Mod(A0[i,j],r)^((r-1)/q),logbase,q)));
    if(trials && D!=H,error("translation drift"));
    if(!trials,
      H=D;
      print("Z coeff ",vector(d,i,k+i^2)," ratios ",A0)
    );
    trials++;
    if(trials==3,break)
  );
  if(trials<3,error("translation coverage"));
  print("N q r g n m t image J ",[G[1],q,r,g,n,m,t[1],#reps,J]," P ",P," tors ",t[3]);
  print("U ",W," H ",H);
  print("digit N q r detH JdetH -JdetH -JdetH/t ",[G[1],q,r,matdet(H)%q,(J*matdet(H))%q,(-J*matdet(H))%q,lift(-J*matdet(H)/Mod(t[1],q))])
};
measure([0,1,0,-25,39],[[1,4],[5,8]],11,23,5);
measure([0,1,0,-25,39],[[1,4],[5,8]],5,11,2);
measure([0,1,1,-1373,19131],[[17,31],[149/4,1157/8]],5,41,6);
measure([0,1,1,-1373,19131],[[17,31],[149/4,1157/8]],43,173,lift(znprimroot(173)));
measure([0,0,1,-1,0],[[0,0]],5,11,2);
measure([0,1,1,-2,0],[[0,0],[1,0]],5,11,2);
measure([0,0,1,-7,6],[[0,2],[1,0],[2,0]],5,31,3);
measure([0,0,1,-7,6],[[0,2],[1,0],[2,0]],7,113,3);
measure([1,-1,0,-79,289],[[6,-1],[4,3],[5,-2],[8,7]],11,199,3);
measure([1,-1,0,-79,289],[[6,-1],[4,3],[5,-2],[8,7]],157,1571,2);
measure([0,-1,0,-289,289],[[0,17],[-8,45]],5,11,2);
measure([0,-1,0,-289,289],[[0,17],[-8,45]],5,31,3);
print("END-SIGN");
