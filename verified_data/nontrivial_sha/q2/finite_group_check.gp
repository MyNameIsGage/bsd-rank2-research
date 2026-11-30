\\ A second finite-prime implementation. Run gp -fq finite_group_check.gp.
ck(b,msg)=if(!b,error(msg));
pointkey(P,p)=if(#P==1,p,lift(P[1]));
main()={
  my(E=ellinit([-456382227,-3752677112114]),forms,A=[1013,1033,1069],pass=List(),n=0);
  my(rational=[[255990,129052966],[618065/16,385385049/64],[-12334,0]]);
  my(expectedS=[14,4,11],expectedMW=[3,2,7],p=11);
  setrand(1);forms=ell2cover(E);
  while(n<50 || p<A[3],
    p=nextprime(p+1);
    if(n>=50&&!setsearch(A,p),next);
    if(#polrootsmod(x^3+E.a4*x+E.a6,p)!=3,next);
    my(er=ellinit(E,p),squares=vector(p),doubles=List(),sel=0,mw=0,k=setsearch(A,p));
    for(t=0,p-1,squares[lift(Mod(t^2,p))+1]=t);
    listput(doubles,p);
    for(t=0,p-1,
      my(ys=ellordinate(er,Mod(t,p)));
      if(#ys,listput(doubles,pointkey(ellmul(er,[Mod(t,p),ys[1]],2),p)));
    );
    doubles=Set(Vec(doubles));
    for(j=1,3,
      my(P=Mod(1,p)*rational[j]);ck(ellisoncurve(er,P),"MW point");
      if(!setsearch(doubles,pointkey(P,p)),mw+=2^(j-1));
    );
    for(i=1,#forms,
      my(f=forms[i][1],M=forms[i][2],witness=0);
      for(t=0,p-1,
        my(v=lift(subst(f,x,Mod(t,p))),yy=squares[v+1]);
        if(yy,
          my(P=substvec(M,[x,y],[Mod(t,p),Mod(yy,p)]));
          ck(ellisoncurve(er,P),"mapped point");
          if(!setsearch(doubles,pointkey(P,p)),sel+=2^(i-1));
          witness=1;break;
        );
      );
      ck(witness,"finite point on cover");
    );
    if(k,
      ck(sel==expectedS[k]&&mw==expectedMW[k],"auxiliary rows");next;
    );
    n++;
    my(b1=hammingweight(bitand(sel,10))%2,b2=hammingweight(bitand(sel,16))%2);
    if(!b1&&!b2,listput(pass,p));
    print([p,mw,sel,b1,b2,2-(b1||b2)]);
  );
  print("surjective primes = ",Vec(pass));print("PASS");
};
iferr(main(),err,print(err);quit(1));
quit(0);
