\\ From the repository root: gp -fq verified_data/q_cancel_test/find_primes.gp
\\ Search good primes r = 1 mod q^2 for the curve y^2+y=x^3+x^2-2x.
require(ok, message) = if(!ok, error(message));

\\ Return the point count and the two q-torsion witnesses, or [].
basis_at(model,q,r) = {
  my(E=ellinit(model,r), n=ellcard(E));
  if(valuation(n,q)!=2, return([]));
  my(m=n/q^2, A=ellmul(E,[0,0],m), B=ellmul(E,[1,0],m));
  if(A==[0] || B==[0], return([]));
  if(ellmul(E,A,q)!=[0] || ellmul(E,B,q)!=[0], return([]));
  if(sum(i=1,q-1,ellmul(E,A,i)==B), return([]));
  [n,lift(A),lift(B)]
};

\\ Ota's plus convention. Enumerate every unit using a primitive root.
moments_at(q,r,M,symbol) = {
  my(g=lift(znprimroot(r)), a=1, bins=vector(q));
  require(znorder(Mod(g,r))==r-1,"ray generator");
  for(i=0,r-2,
    bins[1+i%q] += mseval(M,symbol,[oo,a/r]);
    a = a*g%r;
  );
  my(moments=vector(3,k,
    lift(Mod(sum(j=0,q-1,binomial((-j)%q,k-1)*bins[j+1]),q))
  ));
  require(moments[1]==0 && moments[2]==0,"constant or linear coefficient");
  print("r=",r," g=",g," bins=",bins," moments=",moments);
  moments[3]
};

find_pair(q,r1,bound,expected,M,symbol) = {
  my(model=[0,1,1,-2,0], E=ellinit(model), n=ellcard(ellinit(model,q)));
  require(n%q,"anomalous coefficient prime");
  my(lambda=vector(2,i,
    my(R=ellmul(E,[i-1,0],n), t=-R[1]/R[2]);
    require(valuation(t,q)>=1,"formal parameter");
    lift(Mod(t/q,q))
  ));
  my(h1=moments_at(q,r1,M,symbol));
  require(h1 && #basis_at(model,q,r1),"first prime");
  forstep(r=1+2*q^2,bound,2*q^2,
    if(r==r1 || r==389 || !isprime(r), next);
    my(basis=basis_at(model,q,r));
    if(!#basis, next);
    my(h2=moments_at(q,r,M,symbol));
    if(!h2,next);
    my(alpha=lift(Mod(h1,q)/h2));
    my(t1=lift(Mod(h1,q)*lambda), t2=lift(Mod(h2,q)*lambda));
    my(paired=lift(Mod(-alpha,q)*t2));
    require([r,h1,h2,alpha]==expected,"unexpected search result");
    require(lift(Mod(t1+paired,q))==[0,0],"pair cancellation");
    print("q=",q," r2=",r," ray degree=",q^valuation(r-1,q));
    print("[#E,[m]P,[m]Q]=",basis," lambda=",lambda);
    print("tame c1=",t1," tame c2=",t2," alpha=",alpha," paired r2=",paired);
    return();
  );
  error("no suitable prime within the search bound")
};

zero_control(M,symbol) = {
  my(q=7,r=1692167,E=ellinit([0,1,1,-2,0],r),G=ellgroup(E));
  require(isprime(r) && (r-1)%q^2==0 && G==[241465,7],"eligible control");
  my(m=ellcard(E)/q^2,A=ellmul(E,[0,0],m),B=ellmul(E,[1,0],m));
  require(A!=[0] && ellmul(E,A,2)==B,"Q-2P is locally divisible");
  require(moments_at(q,r,M,symbol)==0,"zero quadratic moment");
  print("q=7 eligible zero control: r=",r," E(F_r)=",G," and [m]Q=2[m]P");
};

run() = {
  my(M,symbol);
  [M,symbol]=msfromell(ellinit([0,1,1,-2,0]),1);
  print("PARI version ",version());
  find_pair(7,38711,1655123,[1655123,6,5,4],M,symbol);
  find_pair(11,2678941,4080847,[4080847,9,9,1],M,symbol);
  find_pair(13,6016063,8089693,[8089693,6,5,9],M,symbol);
  zero_control(M,symbol)
};
iferr(run(),err,print("ERROR: ",err);quit(1));
quit(0)
