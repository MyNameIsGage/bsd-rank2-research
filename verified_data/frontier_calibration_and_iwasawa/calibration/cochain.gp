\\ Exact oriented Manin-edge coordinates on X_0(2834).
entry(M,S,parts,indices)={
  my(c0=chinese(vector(#parts,i,Mod(if(indices[i]<parts[i],indices[i],1),parts[i]))));
  my(d0=chinese(vector(#parts,i,Mod(if(indices[i]<parts[i],1,0),parts[i]))));
  my(c=lift(c0),d=lift(d0),N=prod(i=1,#parts,parts[i]));
  if(c==0,c=N);while(gcd(c,d)!=1,d+=N);
  my(u=bezout(d,c),a=u[1],b=-u[2]);
  if(a*d-b*c!=1,error("unimodular orientation"));
  2*mseval(M,S,[a/c,if(d==0,oo,b/d)]);
};
build(A)={
  my(E=ellinit(A),parts=[2,13,109],M,S);
  [M,S]=msfromell(E,1);
  my(edges=vector(prod(i=1,#parts,parts[i]+1)),pos=1);
  for(i=0,2,for(j=0,13,for(k=0,109,
    edges[pos]=entry(M,S,parts,[i,j,k]);pos++)));
  if(!vecmin(apply(x->type(x)=="t_INT",edges)),error("nonintegral cochain"));
  print("edges ",edges);
  my(cusps=[[1,71],[23,211],[79,14981],[103,51761],[197,26951],[339,271961],[217,416211],[97,196099]]);
  print("controls ",apply(t->[t[1],t[2],2*mseval(M,S,[oo,t[1]/t[2]])],cusps));
  print("mass ",mseval(M,S,[oo,0]));
  print("places ",select(l->(l-1)%5==0 && 2834%l && (l+1-ellap(E,l))%5==0 && sum(i=1,#ellgroup(E,l),ellgroup(E,l)[i]%5==0)==1,primes([2,1650])));
};
