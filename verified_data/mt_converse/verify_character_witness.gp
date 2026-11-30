\\ Exact check for a tame character trivial on 5 and 389. Run with gp -fq.
require(ok,reason)=if(!ok,error(reason));

run()={
  my(E=ellinit([0,1,1,-2,0]), P=[[0,0],[1,0]], q=5, r=2715851, g=Mod(2,r));
  my(Er=ellinit(E[1..5],r), G=ellgroup(Er), n=vecprod(G), m=n/q^2);
  require(isprime(r) && (r-1)%25==0 && znorder(g)==r-1,"ray or generator");
  my(primes=[5,389], roots=vector(2), zeta=g^((r-1)/q));
  for(i=1,2,
    my(k=znlog(Mod(primes[i],r),g,r-1));
    require(k%q==0,"prescribed character at rational prime");
    roots[i]=g^(k/q);
    require(roots[i]^q==Mod(primes[i],r),"fifth root certificate")
  );
  require(#G==2 && G[2]%q==0 && valuation(n,q)==2,"split regular torsion");
  my(A=ellmul(Er,P[1],m), B=ellmul(Er,P[2],m));
  require(ellmul(Er,A,q)==[0] && ellmul(Er,B,q)==[0],"torsion");
  my(pair=ellweilpairing(Er,A,B,q), z=znlog(pair,zeta,q), disc=lift((Mod(z,q)/m)^2));
  require(z!=0,"Kummer rank");
  my(M,phi); [M,phi]=msfromell(E,1);
  require(E.disc==389 && denominator(phi)==1,"model or plus lattice");
  my(a=1,bins=vector(q));
  for(k=0,(r-1)/2-1,bins[1+k%q]+=2*mseval(M,phi,[oo,a/r]);a=a*lift(g)%r);
  require(a==r-1 && vecsum(bins)==0,"all-unit cover or augmentation");
  my(theta=sum(j=0,q-1,bins[j+1]*'x^((-j)%q)), theta1=subst(theta,'x,1+'x));
  my(h=polcoef(theta1,2)%q, norm=polresultant(polcyclo(q),theta));
  require(polcoef(theta1,1)%q==0 && h==(-2*disc)%q && valuation(norm,q)==2,"second digit or valuation");
  print("{\"q\":",q,",\"r\":",r,",\"g\":",lift(g),",\"fifth_roots_of_5_and_389\":",lift(roots),
        ",\"group\":",G,",\"m\":",m,",\"mP\":",lift(A),",\"mQ\":",lift(B),
        ",\"root\":",lift(zeta),",\"weil_value\":",lift(pair),",\"weil_log\":",z,
        ",\"corrected_discriminant\":",disc,",\"bins\":",bins,",\"h\":",h,
        ",\"norm_of_character_value\":",norm,",\"pi_valuation\":",valuation(norm,q),"}");
};
iferr(run(),e,print("ERROR ",e);quit(1));
quit(0)
