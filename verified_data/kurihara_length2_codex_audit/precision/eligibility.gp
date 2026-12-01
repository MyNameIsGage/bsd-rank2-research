leastroot(l) = {
  my(g=2);
  while(znorder(Mod(g,l)) != l-1, g++);
  g
};

localrow(E,l) = {
  if(!isprime(l) || gcd(l,5*389)!=1,error("bad auxiliary prime"));
  my(F=ellinit(E[1..5],l),n=ellcard(F),a=ellap(E,l));
  if(n!=l+1-a || (l-1)%25 || n%25,error("not 25-admissible"));
  my(gr=ellgroup(F));
  if(#gr>1 && gr[2]%5==0,error("noncyclic 5-part"));
  my(P=ellmul(F,[0,0],n/25),Q=ellmul(F,[1,0],n/25));
  if(ellorder(F,P)!=25,error("P projection does not have order 25"));
  my(y=elllog(F,Q,P,25));
  if(ellmul(F,P,y)!=Q,error("unverified local log"));
  [l,n,a,valuation(l-1,5),valuation(n,5),leastroot(l),1,y%5,1,y%25]
};

probe(l,t) = {
  my(E=ellinit([0,1,1,-2,0]),M,S,tab=vector(390));
  print("version ",version());
  print("local ",localrow(E,l)); print("local ",localrow(E,t));
  [M,S]=msfromell(E,1);
  for(i=0,388,tab[i+1]=mseval(M,S,[0,if(i==0,oo,-1/i)]));
  tab[390]=mseval(M,S,[oo,0]);
  if(denominator(tab)!=1,error("nonintegral Manin symbols"));
  print("table ",tab);
  my(c=101,d=151,n=c*d,g=Mod(leastroot(c),c),h=Mod(leastroot(d),d),s=0);
  my(A=vector(c-1,i,znlog(Mod(i,c),g,c-1)%25),B=vector(d-1,i,znlog(Mod(i,d),h,d-1)%25));
  for(i=1,n-1,if(gcd(i,n)==1,s+=A[i%c]*B[i%d]*mseval(M,S,[oo,i/n])));
  print("control ",[c,d,lift(g),lift(h),s,s%25]);
  print("done")
};
iferr(probe(eval(getenv("AUDIT_L")),eval(getenv("AUDIT_T"))),e,print("failed ",e);quit(1));
quit(0)
