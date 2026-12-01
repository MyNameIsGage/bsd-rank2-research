quadratic(p)={
  my(E=ellinit([0,1,1,-2,0]), P=[[0,0],[1,0]], M, f, n=p^2);
  my(a=ellap(E,p), inv=1/Mod(a,p), sum0=0, sum1=0, count=0);
  my(logg=log(1+p+O(p^9)),reg=ellpadicregulator(E,p,6,P)/logg^2,reg2=ellpadicregulator(E,p,4,P)/logg^2);
  if(E.disc!=389 || !a || a%p==1, error("ordinary nonanomalous setup"));
  if(padicprec(reg,p)<2 || padicprec(reg2,p)<2 || valuation(reg-reg2,p)<2, error("height precision"));
  [M,f]=msfromell(E,1);
  my(low=vector(p-1,u,mseval(M,f,[oo,u/p])));
  for(u=1,n-1,if(u%p,
    my(z=lift(Mod(u,n)^(p-1)),j=lift(Mod(-((z-1)/p),p)),weight=binomial(j,2));
    sum0+=weight*mseval(M,f,[oo,u/n]); sum1+=weight*low[u%p]; count++));
  if(count!=p*(p-1),error("unit disc count"));
  my(c2=lift((inv^2*sum0-inv^3*sum1)/2),h=lift(Mod(lift(reg),p)),eps=lift((1-inv)^2));
  print([p,a,count,sum0,sum1,c2,h,eps,lift(Mod(c2,p)/(h*eps)),padicprec(reg,p)]);
};

iferr(quadratic(149),err,print(err);quit(1));quit
