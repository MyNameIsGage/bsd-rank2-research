\\ Consecutive primes with full rational q-torsion and r = 1 mod q^2.
\\ Symplectic-basis Kummer formula from mt_converse/verify_kummer.gp.
check(ok,why)=if(!ok,error(why));

kummer(E,q,r,g,P)={
  my(roots=polrootsmod(elldivpol(E,q),r), z=g^((r-1)/q));
  check(#roots==(q^2-1)/2 && znorder(g)==r-1,"split or ray generator");
  my(T=[roots[1],ellordinate(E,roots[1])[1]],U,pair,K=matrix(2,2));
  for(j=2,#roots,
    U=[roots[j],ellordinate(E,roots[j])[1]];
    pair=ellweilpairing(E,T,U,q); if(pair!=1,break)
  );
  check(pair!=1,"independent basis");
  U=ellmul(E,U,lift(1/Mod(znlog(pair,z,q),q)));
  check(ellmul(E,T,q)==[0] && ellmul(E,U,q)==[0] && ellweilpairing(E,T,U,q)==z,"symplectic basis");
  for(i=1,2,
    K[1,i]=(-znlog(elltatepairing(E,U,P[i],q)^((r-1)/q),z,q))%q;
    K[2,i]=znlog(elltatepairing(E,T,P[i],q)^((r-1)/q),z,q);
  );
  return([lift(T),lift(U),[Vec(K[,1]),Vec(K[,2])],matdet(K)%q])
};

scan(q,target,model,P)={
  my(E=ellinit(model), nonzero=0, tested=0, order_candidates=0, step=2*q^2);
  check(ellisoncurve(E,P[1]) && ellisoncurve(E,P[2]),"rational generators");
  forprimestep(r=1+step,2^31-1,step,
    if(E.disc%r==0,next);
    tested++;
    my(a=ellap(E,r), n=r+1-a);
    if(n%q^2,next);
    order_candidates++;
    my(Er=ellinit(E[1..5],r), G=ellgroup(Er));
    check(vecprod(G)==n,"group order");
    if(#G!=2 || G[2]%q,next);
    my(g=znprimroot(r), K=kummer(Er,q,r,g,P));
    print("{\"q\":",q,",\"r\":",r,",\"trace\":",a,",\"group\":",G,",\"g\":",lift(g),
          ",\"zeta\":",lift(g^((r-1)/q)),",\"T\":",K[1],",\"U\":",K[2],",\"columns\":",K[3],
          ",\"w\":",K[4],",\"progression_primes\":",tested,",\"order_candidates\":",order_candidates,"}");
    if(K[4],nonzero++;if(nonzero==target,break))
  );
  check(nonzero==target,"scan exceeded bound")
};
