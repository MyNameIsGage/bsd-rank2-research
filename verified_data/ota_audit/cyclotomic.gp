\\ Run from the repository root with gp -fq verified_data/ota_audit/cyclotomic.gp.
\\ The full real Neron period is twice the real identity-component period here.
default(parisizemax,512000000);
require(ok, msg) = if(!ok, error(msg));

\\ Exact ordinary stabilized modular-symbol mass on every disc modulo p^3.
\\ The exponent j of 1+p and its binomial weight are determined modulo p^2.
ordinary_coefficient(E, M, phi, p) = {
  my(m=p^2, depth=p^3, generator=Mod(1+p,depth), power=Mod(1,depth));
  my(teich=vector(p-1,i,Mod(i,depth)^m), ap=ellap(E,p));
  my(roots=polrootspadic('x^2-ap*'x+p,p,3));
  my(alpha=select(x->valuation(x,p)==0,roots)[1], inv=1/Mod(lift(alpha),m));
  my(top=0, lower=0, seen=vector(depth));
  for(j=0,m-1,
    for(i=1,p-1,
      my(a=lift(power*teich[i]), weight=binomial(j,2));
      require(a%p && !seen[a],"repeated or nonunit disc");
      seen[a]=1;
      top+=weight*mseval(M,phi,[oo,a/depth]);
      lower+=weight*mseval(M,phi,[oo,(a%m)/m]);
    );
    power*=generator;
  );
  require(vecsum(seen)==(p-1)*m && power==1,"incomplete coverage");
  lift((inv^3*top-inv^4*lower)/2)
};

run() = {
  my(E=ellinit([0,1,1,-2,0]), points=[[0,0],[1,0]], M,phi);
  my(primes=[7,11,13], expected_c=[33,42,81], expected_reg=[48,4,113]);
  [M,phi]=msfromell(E,1);
  require(E.disc==389 && denominator(phi)==1,"model or plus symbol");
  for(i=1,3,
    my(p=primes[i], logg=log(1+p+O(p^9)));
    my(c2=ordinary_coefficient(E,M,phi,p));
    my(d2=ellpadicL(E,p,5,[0,0],2,1));
    \\ Taylor 2!, period conversion 2, and T=(1+p)^s-1.
    \\ The constant and linear terms vanish at 389a1 by rank two, as in SW.
    my(analytic=d2/(4*logg^2));
    my(reg=ellpadicregulator(E,p,7,points)/logg^2);
    require(padicprec(analytic,p)>=2 && padicprec(reg,p)>=2,"precision");
    require(c2==expected_c[i] && lift(Mod(lift(analytic),p^2))==c2,"L coefficient");
    require(lift(Mod(lift(reg),p^2))==expected_reg[i],"normalized regulator");
    print("q=",p," ap=",ellap(E,p)," full c2 mod q^2=",c2,
          " Reg_gamma mod q^2=",expected_reg[i],
          " valuations=",[valuation(c2,p),valuation(reg,p)]);
  );
};
iferr(run(),e,print("ERROR ",e);quit(1));
quit(0)
