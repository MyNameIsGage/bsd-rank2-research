\\ Input basis comes from the sweep's independently checked rational q-torsion points.
\\ Use the orientation and point order of mt_converse/verify_kummer.gp.
require(ok, reason) = if(!ok, error(reason));

pairings(q,r,g,T,U) = {
  my(E=ellinit([0,1,1,-2,0],r), P=[[0,0],[1,0]], z=Mod(g,r)^((r-1)/q));
  require(isprime(q) && isprime(r) && (r-1)%q^2==0 && znorder(Mod(g,r))==r-1,"primes or ray generator");
  require(ellisoncurve(E,T) && ellisoncurve(E,U) && ellmul(E,T,q)==[0] && ellmul(E,U,q)==[0],"torsion");
  my(d=znlog(ellweilpairing(E,T,U,q),z,q));
  require(d!=0,"dependent torsion pair");
  U=ellmul(E,U,lift(1/Mod(d,q)));
  require(ellweilpairing(E,T,U,q)==z,"orientation");
  my(K=matrix(2,2), exponent=(r-1)/q);
  for(i=1,2,
    K[1,i]=(-znlog(elltatepairing(E,U,P[i],q)^exponent,z,q))%q;
    K[2,i]=znlog(elltatepairing(E,T,P[i],q)^exponent,z,q);
  );
  my(G=ellgroup(E), n=vecprod(G), m=n/q^2, w=matdet(K)%q, shortcut=-1);
  require(#G==2 && G[2]%q==0 && ellcard(E)==n,"split group structure");
  if(m%q,
    my(A=ellmul(E,P[1],m), B=ellmul(E,P[2],m));
    require(ellmul(E,A,q)==[0] && ellmul(E,B,q)==[0],"regular-stratum torsion");
    my(power=if(A==[0] || B==[0],0,znlog(ellweilpairing(E,A,B,q),z,q)));
    shortcut=lift(Mod(power,q)/m);
    require(shortcut==w,"regular-stratum comparison")
  );
  return([q,r,G,lift(z),d,[Vec(K[,1]),Vec(K[,2])],w,shortcut])
};
