\\ Construct a fresh modular symbol with period attached to this minimal model.
certificate(p,l,m) = {
  my(E=ellinit([0,1,1,-2,0]),M,S,n=l*m);
  [M,S]=msfromell(E,1);
  my(table=vector(390),checks=List());
  for(i=0,388,table[i+1]=mseval(M,S,[0,if(i==0,oo,-1/i)]));
  table[390]=mseval(M,S,[oo,0]);
  print("edges ",table);
  setrand(p+20261201);
  while(#checks<64,my(a=random(n-1)+1);
    if(gcd(a,n)==1,listput(checks,[a,mseval(M,S,[oo,a/n])])));
  print("checks ",Vec(checks));
  foreach([[l,m],[m,l]],v,
    my(t=v[1],other=v[2],ap=ellap(E,other),inverse=lift(Mod(other,t)^(-1)));
    my(single=vector(t-1,a,mseval(M,S,[oo,a/t])));
    my(norm=vector(t-1,a,ap*single[a]-single[a*other%t]-single[a*inverse%t]));
    print("marginal ",norm)
  );
};
iferr(certificate(eval(getenv("AUDIT_Q")),eval(getenv("AUDIT_L")),eval(getenv("AUDIT_M"))),err,print("error ",err);quit(1));
quit(0)
