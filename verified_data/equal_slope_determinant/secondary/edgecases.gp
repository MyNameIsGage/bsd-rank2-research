scan_edge(q) = {
  my(I=[0,0,0,-456382227,-3752677112114], E=ellinit(I));
  my(P=[255990,129052966], Q=[618065/16,385385049/64], nz=0, zc=0, last=0);
  forprimestep(l=1+2*q,1500000,2*q,
    if(194040%l==0,next);
    last=l;
    my(a=ellap(E,l),n=l+1-a);
    if(n%q,next);
    my(v=valuation(n,q));
    if(zc>0 && (v==1 || nz>=2),next);
    my(D=ellinit(I,l),m=n/q,V=ellmul(D,P,m),W=ellmul(D,Q,m),zero=(V==[0]&&W==[0]));
    if((zero&&zc>0)||(!zero&&(v==1||nz>=2)),next);
    my(G=ellgroup(D));
    if(#G==2 && G[2]%q==0,next);
    my(g=lift(znprimroot(l)),z=Mod(g,l)^((l-1)/q),x=0,y=0,t=0);
    if(zero,zc++,
      nz++;
      my(T=if(V!=[0],V,W),M=if(V!=[0],P,Q));
      for(j=0,q-1,if(ellmul(D,T,j)==V,x=j);if(ellmul(D,T,j)==W,y=j));
      if(ellmul(D,T,x)!=V || ellmul(D,T,y)!=W,error("projection"));
      t=znlog(elltatepairing(D,T,M,q)^((l-1)/q),z,q);
      if(!t,error("zero Tate weight"));
    );
    print("{\"q\":",q,",\"l\":",l,",\"a\":",a,",\"n\":",n,",\"g\":",g,",\"x\":",x,",\"y\":",y,",\"tau\":",if(zero,"null",t),",\"v\":",v,",\"group\":",G,"}");
    if(nz==2 && zc,break);
  );
  print("{\"q\":",q,",\"last_scanned\":",last,",\"nonzero_higher\":",nz,",\"zero_rows\":",zc,"}");
};
iferr(scan_edge(13);scan_edge(17),e,print(e);quit(1));quit(0)
