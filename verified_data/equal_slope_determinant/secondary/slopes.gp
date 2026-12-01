coords(D,T,V,q) = {
  for(x=0,q-1,if(ellmul(D,T,x)==V,return(x)));
  error("point outside selected subgroup");
};
scan(q) = {
  my(I=[0,0,0,-456382227,-3752677112114],E=ellinit(I));
  my(P=[255990,129052966],Q=[618065/16,385385049/64],seen=0);
  if(!ellisoncurve(E,P)||!ellisoncurve(E,Q)||ellglobalred(E)[1]!=194040,error("curve"));
  forprimestep(l=1+2*q,70000,2*q,
    if(194040%l==0,next);
    my(a=ellap(E,l),n=l+1-a);
    if(n%q || (n/q)%q==0,next);
    my(D=ellinit(I,l),m=n/q,V=ellmul(D,P,m),W=ellmul(D,Q,m));
    my(g=lift(znprimroot(l)),z=Mod(g,l)^((l-1)/q),x=0,y=0,t=0);
    if(V!=[0]||W!=[0],
      my(M=if(V!=[0],P,Q),T=if(V!=[0],V,W));
      x=coords(D,T,V,q);y=coords(D,T,W,q);
      t=znlog(elltatepairing(D,T,M,q)^((l-1)/q),z,q);
      if(t==0,error("zero reduced pairing"));
    );
    print(q," ",l," ",a," ",n," ",g," ",x," ",y," ",t);
    seen++;if(seen==18,break);
  );
  if(seen!=18,error("bound"))
};
iferr(scan(13);scan(17),e,print(e);quit(1));quit(0)
