\\ Each summand is evaluated at its own rational cusp; the CRT scan visits both signs.
run()={
  my(E=ellinit([1,0,0,-27,94]), P=[9,20], Q=[23,97], L=[71,311], g=[7,17], n=71*311, s=msfromell(E,1));
  my(bins=matrix(5,5),tot=0);
  for(i=0,69,for(j=0,309,my(a=lift(chinese(Mod(g[1],71)^i,Mod(g[2],311)^j)));
    bins[1+i%5,1+j%5]+=mseval(s[1],s[2],[oo,a/n])));
  for(i=1,5,for(j=1,5,tot+=(i-1)*(j-1)*bins[i,j]));
  print("plus-symbol matrix by residue log in CRT order ",bins);
  print("mixed integer ",tot,"; mod 5 ",tot%5);
  my(kernels=vector(2),common=List());
  for(i=1,2,my(A=ellinit(E,L[i]),m=ellcard(A),K=List());
    if(valuation(m,5)!=1,error("unexpected order"));
    for(a=0,4,for(b=0,4,my(R=elladd(A,ellmul(A,P,a),ellmul(A,Q,b)));
      if(ellmul(A,R,m/5)==[0],listput(K,[a,b]))));
    kernels[i]=Set(Vec(K));print("ell, order, kernel ",[L[i],m,kernels[i]]));
  common=setintersect(kernels[1],kernels[2]);
  my(p=5,h=5,m=p^(h+1),alpha=Mod(1,p^h),a5=ellap(E,p),t=0);
  for(i=1,p^h-1,if(i%5 && (i^2-a5*i+p)%p^h==0,alpha=Mod(i,p^h);break));
  for(j=0,p^h-1,my(v=Mod(6,m)^j, bin=binomial(j,2));for(k=1,4,
    my(u=lift(v*Mod(k,m)^(p^h)),v0=u%(m/p));
    t+=bin*(alpha^(-h-1)*mseval(s[1],s[2],[oo,u/m])-alpha^(-h-2)*mseval(s[1],s[2],[oo,v0/(m/p)]))));
  my(reg=ellpadicregulator(E,5,9,[P,Q])/log(6+O(5^12))^2);
  print("Selmer bound: c2, Rgamma mod 3125, Tam, trace at 5, rank bounds, torsion ",[lift(t),lift(reg)%3125,ellglobalred(E)[3],a5,ellrank(E)[1..2],elltors(E)[1]]);
  if(tot!=1955 || common!=[[0,0]] || lift(t)!=2875 || lift(reg)%3125!=2050 || ellglobalred(E)[3]!=5,error("counterexample arithmetic"));
  print("PASS")
};
iferr(run(),e,print(e);quit(1));quit
