\\ Emit local data and exact level-389 Manin symbols for the larger probes.
datum(E,p,l,wantHigher) = {
  my(G=ellinit(E[1..5],l),d=ellcard(G),v=valuation(d,p));
  if(v==0 || (v>1)!=wantHigher,return([]));
  my(D=ellgroup(G));
  if(#D>1 && D[2]%p==0,return([]));
  my(z=Mod(1,l),P=[0*z,0*z],Q=[z,0*z],A=ellmul(G,P,d/p),B=ellmul(G,Q,d/p));
  my(R=if(A==[0],Q,P),U=if(A==[0],B,A));
  if(U==[0],return([]));
  my(X=if(A==[0],[0,1],[1,if(B==[0],0,elllog(G,B,U,p))]));
  if(ellmul(G,U,X[1])!=A || ellmul(G,U,X[2])!=B,error("bad slope"));
  my(g=2);while(znorder(g*z)!=l-1,g++);
  my(e=(l-1)/p, Z=(g*z)^e, T=elltatepairing(G,U,R,p)^e,h=0);
  while(h<p && Z^h!=T,h++);
  if(h==0 || h==p,error("singular pairing"));
  [l,d,g,X[1],X[2],h,lift(T)]
};
exportdata(p,nLow,nHigh) = {
  my(E=ellinit([0,1,1,-2,0]),M,S,low=0,high=0,row);
  print("version ",version());
  forprime(l=2,50000,
    if(l%p==1 && l!=389,
      if(low<nLow,row=datum(E,p,l,0);if(#row,print("local ",row);low++));
      if(high<nHigh,row=datum(E,p,l,1);if(#row,print("local ",row);high++));
      if(low==nLow && high==nHigh,break)
    )
  );
  if(low!=nLow || high!=nHigh,error("insufficient primes"));
  [M,S]=msfromell(E,1);
  my(V=vector(390));
  for(i=0,388,V[i+1]=mseval(M,S,[0,if(i==0,oo,-1/i)]));
  V[390]=mseval(M,S,[oo,0]);
  if(denominator(V)!=1,error("denominators"));
  print("table ",V);
  print("done")
};
iferr(exportdata(eval(getenv("PROBE_Q")),eval(getenv("PROBE_LOW")),eval(getenv("PROBE_HIGH"))),e,print("failed ",e);quit(1));
quit(0)
