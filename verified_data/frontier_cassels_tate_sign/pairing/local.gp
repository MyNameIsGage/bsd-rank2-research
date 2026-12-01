\\ Local Kummer tests in the smooth group and its formal kernel.
digit(C,P)={
  my(n=5+1-ellap(C,5),A=ellmul(C,P,n));
  if(n%5==0,error("anomalous coefficient prime"));
  if(A==[0],return(0));
  my(t=-A[1]/A[2]);
  if(valuation(t,5)<1,error("formal group test"));
  lift(Mod(t/5,5))
};
run()={
  my(P1=if(target==2834,[-10,109],[2,26]),S=factor(abs(F.disc))[,1]);
  print("PARI ",version()," curve ",target);
  for(i=1,#S,my(p=S[i],c=elllocalred(F,p)[4],ns=p-ellap(F,p),v=valuation(ns*c,5),images=[0,0]);
    if(v>1,error("bad-place test needs cyclic quotient of order five"));
    if(v,for(j=1,2,my(A=ellmul(F,[P1,P2][j],ns*c/5));images[j]=(A!=[0] && valuation(A[1],p)>=0)));
    print("bad place [p,Tamagawa of F,smooth group order,nonzero Kummer images of P1 and P2] ",[p,c,ns,images])
  );
  print("formal t([#F(F5)]P)/5 mod 5 on [P1,P2] ",apply(P->digit(F,P),[P1,P2]));
  if(target==2834,
    my(p=109,n=110,A=ellmul(F,P1,n/5),B=ellmul(F,P2,n/5),k109=-1);
    for(j=0,4,my(C=ellmul(F,A,j));if(C!=[0] && Mod(C[1]-B[1],p)==0 && Mod(C[2]-B[2],p)==0,k109=j));
    if(k109<0,error("missing local coordinate"));
    print("P2 - k P1 locally zero [k at 5,k at 109] ",[lift(Mod(digit(F,P2),5)/digit(F,P1)),k109]);
  );
  if(target==196794,
    my(F0=elladd(F,elladd(F,ellmul(F,P1,2),P2),[29,161]),a=digit(F,P2),b=digit(F,F0),R=[-14967,7490]);
    print("5-adic digits on F0 and R, in their own formal parameters ",[b,digit(E,R)]);
    if(b,print("P2 - k F0 is locally zero at 5, k=",lift(Mod(a,5)/b)))
  );
  forprime(p=2,200, if(p!=5 && F.disc%p && E.disc%p,
    my(v=[ellap(E,p),ellap(F,p)]);
    if((v[1]-v[2])%25,if((v[1]-v[2])%5,error("bad mod-5 traces"));print("mod-25 lift obstruction [p,a_E,a_F] ",[p,v[1],v[2]]);break)
  ));
  print("PASS")
};
iferr(run(), err, print(err); quit(1));
quit;
