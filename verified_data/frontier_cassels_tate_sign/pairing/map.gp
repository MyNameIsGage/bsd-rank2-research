\\ Construct actual maps on all the nonzero points of F[5].
squareY(C,z)=4*z^3+C.b2*z^2+2*C.b4*z+C.b6;
signedY(C,A)=2*A[2]+C.a1*A[1]+C.a3;
mapPoint(A,xe,u) = {
  if(A==[0],return([0]));
  my(s=5*A[1],a=subst(xe,'y,s),b=subst(u,'y,s)*signedY(F,A));
  [a,(b-E.a1*a-E.a3)/2]
};
tate(C,A,B,l)=elltatepairing(C,A,B,5)^((l-1)/5);
\\ Each line is normalized to leading coefficient +1 at O in t=-x/y.
millerLine(C,A,B,P)={
  my(S=elladd(C,A,B));
  if(S==[0],return(P[1]-A[1]));
  my(slope=if(A==B,(3*A[1]^2+2*C.a2*A[1]+C.a4-C.a1*A[2])/signedY(C,A),(B[2]-A[2])/(B[1]-A[1])));
  (slope*(P[1]-A[1])-P[2]+A[2])/(P[1]-S[1])
};
miller5(C,A,P)={
  my(B=elladd(C,A,A),D=elladd(C,B,B));
  millerLine(C,A,A,P)^2*millerLine(C,B,B,P)*millerLine(C,D,A,P)
};
run()={
  my(f=elldivpol(F,5,'y),e=elldivpol(E,5,'y),m=5^11*subst(f,'y,'y/5),K=nfinit(m));
  my(xf=Mod('y/5,m),maps=nfisincl(e,f), good=0);
  print("version ",version()," conductor ",target);
  if(!polisirreducible(m)||!polisirreducible(e)||#maps!=2,error("unexpected torsion fields"));
  if(#nfroots(K,'x^2-squareY(F,xf))!=0,error("expected quadratic ordinate extension"));
  print("s=5*x_F satisfies ",m);
  my(P1=if(target==2834,[-10,109],[2,26]));
  my(F0=if(target==196794,elladd(F,elladd(F,ellmul(F,[2,26],2),[-1,5]),[29,161]),[0]),R=[-14967,7490]);
  for(i=1,#maps,
    my(xe0=subst(maps[i],'y,xf),rat=squareY(E,xe0)/squareY(F,xf),roots=nfroots(K,'x^2-rat));
    if(subst(e,'y,xe0)!=0,error("x-map misses 5-torsion"));
    if(#roots!=2,error("wrong number of y lifts"));
    my(xe=lift(xe0),u=lift(roots[1]),l=0,d=0);
    if(Mod(u,m)^2!=rat,error("incorrect y lift"));
    forprime(p=7,30000,
      if(E.disc%p==0 || F.disc%p==0 || (denominator(xe,1)*denominator(u,1))%p==0 || p%5!=1 || ellap(F,p)%5!=2,next);
      my(xs=polrootsmod(f,p));
      if(#xs!=12,next);
      my(D=ellinit(F,p),C=ellinit(E,p),Ts=apply(z->[z,ellordinate(D,z)[1]],xs));
      my(T=Ts[1],Us=select(B->ellweilpairing(D,T,B,5)!=1,Ts));
      if(!#Us,error("torsion basis"));
      my(U=Us[1],W=ellweilpairing(D,T,U,5),We=ellweilpairing(C,mapPoint(T,xe,u),mapPoint(U,xe,u),5));
      d=znlog(We,W,5);
      if(d!=2,l=p;break);
      if(target==196794,
        my(ref=apply(A->tate(D,A,F0,p)^2,[T,U]),actual=apply(A->tate(C,mapPoint(A,xe,u),R,p),[T,U]));
        if(ref==[1,1],next);
        if(actual!=ref,if(actual!=apply(a->1/a,ref),error("Mordell-Weil sign"));u=-u);
        print("rank-one marking test [ell, transported F, E with selected sign] ",[p,lift(ref),lift(apply(A->tate(C,mapPoint(A,xe,u),R,p),[T,U]))])
      );
      my(all=concat([[0]],concat(Vec(Ts),apply(A->ellneg(D,A),Vec(Ts)))));
      if(#Set(all)!=25 || #Set(apply(A->mapPoint(A,xe,u),all))!=25,error("missing torsion points"));
      for(j=1,25,for(k=1,25,
        if(mapPoint(elladd(D,all[j],all[k]),xe,u)!=elladd(C,mapPoint(all[j],xe,u),mapPoint(all[k],xe,u)),error("not a group map"))
      ));
      my(divcheck=0);
      for(j=1,100,my(S=ellmul(D,P1,j));if(S==[0],next);
        my(QS=elladd(D,U,S),PS=ellsub(D,T,S),NS=ellneg(D,S),test);
        if(QS==[0]||PS==[0]||QS==T||S==T,next);
        iferr(test=miller5(D,T,QS)*miller5(D,U,NS)/(miller5(D,T,S)*miller5(D,U,PS)),err,next);
        if(test!=W,error("disjoint divisor quotient differs from PARI Weil pairing"));
        print("disjoint divisor quotient [ell, T, U, shift, computed, PARI] ",[p,lift(T),lift(U),lift(S),lift(test),lift(W)]);
        divcheck=1;break
      );
      if(!divcheck,error("no regular disjoint-divisor control"));
      my(checks=[0,0],units=[0,0]);
      for(h=1,2,my(P=[P1,P2][h]);
        for(j=1,12,my(A=Ts[j],val);
          iferr(val=miller5(D,A,P),err,next);
          if(!val,next);
          val=val^((p-1)/5);
          if(val!=tate(D,A,P,p),error("Miller/Tate disagreement"));
          checks[h]++;if(val!=1,units[h]++)
        )
      );
      if(!vecmin(units),next);
      print("split-prime tests [ell, Weil on F, Weil on E, d, additions, Miller checks on P1,P2, nonidentity] ",[p,lift(W),lift(We),d,625,checks,units]);
      l=p;break
    );
    if(l==0,error("no suitable split prime"));
    if(d!=2,print("other x-map [ell,multiplier] ",[l,d]);next);
    good++;
    print("x_E(phi(T)) = ",xe);
    print("Y_E(phi(T))/Y_F(T) = ",u);
    my(Yf=Mod('x,'x^2-squareY(F,xf)),T=[xf,(Yf-F.a1*xf-F.a3)/2]);
    if(!ellisoncurve(F,T)||ellmul(F,T,5)!=[0],error("generic input point"));
    my(Te=mapPoint(T,xe,u));
    if(!ellisoncurve(E,Te)||ellmul(E,Te,5)!=[0],error("generic output point"));
    for(h=1,2,my(a=miller5(F,T,[P1,P2][h])^(-2));
      if(!a,error("vanishing global Kummer representative"));
      my(A=lift(a));
      print("w1(V",h,") for w(S)(T)=e_div(S,T), inverse-square Miller [constant, Y_F coefficient] ",[lift(polcoef(A,0,'x)),lift(polcoef(A,1,'x))])
    );
  );
  if(good!=1,error("expected one map with multiplier two"));
  print("PASS")
};
iferr(run(), err, print(err); quit(1));
quit;
