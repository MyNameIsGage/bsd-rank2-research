checks() = {
  my(ns=eval(getenv("KURIHARA_N")),E=ellinit([0,1,1,-2,0]),M,S);
  [M,S]=msfromell(E,1);
  my(table=vector(390));
  for(i=0,388,table[i+1]=mseval(M,S,[0,if(i==0,oo,-1/i)]));
  table[390]=mseval(M,S,[oo,0]);
  print("edges ",table);
  foreach(ns,n,
    setrand(n+389);
    my(points=List());
    while(#points<64,my(a=1+random(n-1));if(gcd(a,n)==1,listput(points,[a,mseval(M,S,[oo,a/n])])));
    print("C ",[n,Vec(points)]));
};
iferr(checks(),e,print("error ",e);quit(1));
quit(0)
