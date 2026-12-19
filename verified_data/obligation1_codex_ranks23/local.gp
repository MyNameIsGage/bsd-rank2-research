setup(N)={
  coeff=if(N==389,[0,1,1,-2,0],[1,0,0,0,1]);
  pts=if(N==389,[[0,0],[1,0]],[[0,1],[-1,1]]);
  E=ellinit(coeff); sc=if(N==389,1,2);
  my(M,s); [M,s]=msfromell(E,1);
  if(ellglobalred(E)[1]!=N,error("conductor"));
  if(ellisomat(E,,1)[2]!=Mat(1),error("isogeny class")); print([N,E.disc,ellglobalred(E)[3],ellap(E,N),elltors(E)[1],ellrank(E)[1..2],vector(6,i,ellap(E,prime(i))),denominator(s)]);
  print(sc*concat(vector(N,i,mseval(M,s,[if(i==1,oo,1/(i-1)),0])),[mseval(M,s,[0,oo])]));
  print(sc*vector(20,i,mseval(M,s,[oo,i/101])));
};
row(q,r)={
  my(A=ellinit(coeff,r),G=ellgroup(A),g=2,U=[],V=[],z,e,H,fac=factor(r-1));
  if(!isprime(r)||!isprime(q)||r==q||E.disc%r==0||#G!=2||G[2]%q|| (r-1)%q,error("split"));
  while(znorder(Mod(g,r),[r-1,fac])!=r-1,g++);
  z=Mod(g,r)^((r-1)/q);
  for(x=2,2000,
    my(roots=ellordinate(A,x)); if(!#roots,next);
    my(X=[Mod(x,r),roots[1]],n=ellorder(A,X,G[1])); if(n%q,next);
    my(T=ellmul(A,X,n/q)); if(!#U,U=T;next);
    my(b=ellweilpairing(A,U,T,q)); if(b!=1,V=T;e=znlog(b,z,q);break));
  if(!#V||!e,error("basis"));
  H=matrix(2,2,i,j,znlog(elltatepairing(A,[U,V][i],pts[j]*Mod(1,r),q)^((r-1)/q),z,q));
  print([q,r,g,G,e,Vec(H[1,]),Vec(H[2,]),lift((Mod(matdet(H),q)/e)^2)]);
};
