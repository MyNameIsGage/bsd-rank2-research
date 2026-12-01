table(q)={
  my(E=ellinit([0,1,1,-2,0]),M,S,a=ellap(E,q),n=q^2,v=vector(390),set=List(),u,j);
  [M,S]=msfromell(E,1);
  for(i=0,388,v[i+1]=mseval(M,S,[0,if(i==0,oo,-1/i)]));
  v[390]=mseval(M,S,[oo,0]);
  if(denominator(v)!=1,error("nonintegral Manin values"));
  print("meta ",[q,a,E.disc,mseval(M,S,[oo,0]),version()]);
  print("table ",v);
  setrand(389139);
  for(i=1,30,u=if(i==1,n-1,if(i==2,n-2,if(i==3,(n+1)/2,random(n-1)+1)));
    if(u%q==0,u++);j=lift(Mod(-(lift(Mod(u,n)^(q-1))-1)/q,q));
    listput(set,[u,j,mseval(M,S,[oo,u/n]),mseval(M,S,[oo,(u%q)/q])]));
  print("samples ",Vec(set))
};
iferr(table(eval(getenv("AUDIT_PRIME"))),e,print(e);quit(1));quit
