\\ Consecutive split primes with nonzero Kummer determinant. Standalone PARI/GP.
search(q) = {
  my(I=[0,0,0,-456382227,-3752677112114], E=ellinit(I), found=0, tested=0, P=[[255990,129052966],[618065/16,385385049/64]]);
  forprimestep(r=1+2*q^2,400000001,2*q^2,
    if(194040%r==0,next);
    tested++;
    my(a=ellap(E,r),n=r+1-a);
    if(n%q^2,next);
    my(D=ellinit(I,r), G=ellgroup(D));
    if(#G!=2 || G[2]%q,next);
    my(g=lift(znprimroot(r)), zeta=Mod(g,r)^((r-1)/q), roots=polrootsmod(elldivpol(D,q),r));
    if(#roots!=(q^2-1)/2,error("division polynomial"));
    my(T=[roots[1],ellordinate(D,roots[1])[1]],U,e);
    for(j=2,#roots,U=[roots[j],ellordinate(D,roots[j])[1]];e=ellweilpairing(D,T,U,q);if(e!=1,break));
    U=ellmul(D,U,lift(1/Mod(znlog(e,zeta,q),q)));
    if(ellweilpairing(D,T,U,q)!=zeta,error("symplectic normalization"));
    my(K=matrix(2,2));
    for(i=1,2,
      K[1,i]=(-znlog(elltatepairing(D,U,P[i],q)^((r-1)/q),zeta,q))%q;
      K[2,i]=znlog(elltatepairing(D,T,P[i],q)^((r-1)/q),zeta,q)%q);
    my(w=matdet(K)%q);
    print("{\"q\":",q,",\"r\":",r,",\"a_r\":",a,",\"group\":",G,",\"tested\":",tested,",\"g\":",g,",\"T\":",lift(T),",\"U\":",lift(U),",\"kummer_columns\":",[Vec(K[,1]),Vec(K[,2])],",\"w\":",w,"}");
    if(w,found++;if(found==20,break))
  );
  if(found<20,error("search range exhausted"))
};
iferr(search(5);search(7),e,print(e);quit(1));quit(0)
