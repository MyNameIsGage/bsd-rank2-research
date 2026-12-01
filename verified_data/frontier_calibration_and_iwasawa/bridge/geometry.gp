\\ Curve and basis are parameters. W is fixed to the analytic discrete logarithm root.
ray(E,B,p,l)={
  my(C=ellinit(E[1..5],l),h=ellcard(C),prime=factor(p)[1,1]);
  if((l-1)%p || h%p || (#C.cyc>1 && C.cyc[2]%prime==0),return([]));
  my(U=ellmul(C,B[1],h/p),V=ellmul(C,B[2],h/p));
  my(useP=(ellorder(C,U)==p));if(!useP && ellorder(C,V)!=p,return([]));
  my(H=if(useP,B[1],B[2]),W=if(useP,U,V));
  my(row=if(useP,[1,elllog(C,V,U,p)],[elllog(C,U,V,p),1]));
  my(g=2);while(znorder(Mod(g,l))!=l-1,g++);
  my(z=Mod(g,l)^((l-1)/p), t=elltatepairing(C,W,H,p)^((l-1)/p));
  my(b=znlog(t,z,p));
  if(b==[] || gcd(b,p)!=1,error("degenerate reduced Tate weight"));
  [l,h,g,row[1],row[2],b,lift(t)]
};
geometry(E,B,p,N,pair)={
  my(M,S);[M,S]=msfromell(E,1);
  my(table);
  if(isprime(N),
    table=vector(N+1);for(i=0,N-1,table[i+1]=mseval(M,S,[0,if(i==0,oo,-1/i)]));
    table[N+1]=mseval(M,S,[oo,0]),
    if(N!=1141,error("unsupported composite level"));
    table=vector(8*164,i,
      my(A=(i-1)%8,Bb=(i-1)\8,c=if(A==7,7,1)*if(Bb==163,163,1));
      my(d=lift(chinese(Mod(if(A==7,1,c*A),7), Mod(if(Bb==163,1,c*Bb),163))));
      my(u=bezout(c,d));if(u[3]!=1,error("nonprimitive cusp representative"));
      mseval(M,S,[u[2]/c,if(d,-u[1]/d,oo)])
    )
  );
  my(d=denominator(table));print("den ",d);print("edges ",d*table);
  print("pari ",version());
  my(rows=List());
  if(#pair,
    foreach(pair,l,my(r=ray(E,B,p,l));if(!#r,error("invalid fixed prime"));listput(rows,r)),
    forprimestep(l=1,250000,2*p,if(N%l==0,next);my(r=ray(E,B,p,l));if(#r && (!#rows || gcd(r[4]*rows[1][5]-r[5]*rows[1][4],p)==1),listput(rows,r);if(#rows==2,break)))
  );
  if(#rows!=2,error("missing transverse pair"));
  print("rows ",Vec(rows));
  my(n=rows[1][1]*rows[2][1]);
  print("cusps ",vector(15,i,my(a=max(1,(n-1)*i\16));while(gcd(a,n)>1,a++);[a,d*mseval(M,S,[oo,a/n])]));
  print("invariants ",[E.disc,ellglobalred(E)[3],elltors(E)[1],ellap(E,factor(p)[1,1]),if(E.disc>0,2,1)])
};
