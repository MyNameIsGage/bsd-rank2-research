\\ Find consecutive completely split primes among the r = 1 (mod q^2).
\\ The companion Python driver supplies q, start index and requested count.
\\ E is the minimal model y^2 + y = x^3 + x^2 - 2x.
split_search(q, after_r, requested) = {
  my(E=ellinit([0,1,1,-2,0]), step=2*q^2);
  my(k=(after_r-1)\step+1, hits=List(), tested=0, candidates=0);
  my(checksum=0, block=16384, checksum_modulus=2147483647);
  if(!isprime(q) || q<5 || q==389 || after_r<1 || requested<1, error("invalid inputs"));
  while(#hits < requested,
    my(first=1+step*k, past_last=1+step*(k+block-1)+1);
    forprimestep(r=first,past_last,step,
      if(r==389, next);
      tested++;
      my(a=ellap(E,r), n=r+1-a);
      checksum=(checksum*257+lift(Mod(a,checksum_modulus)))%checksum_modulus;
      if(n%q^2, next);
      candidates++;
      my(G=ellgroup(E,r));
      if(vecprod(G)!=n,error("point count and invariant factors disagree"));
      if(#G==2 && G[2]%q==0,
        listput(hits,[r,a,G,tested,candidates,checksum]);
        if(#hits==requested,break)
      )
    );
    k+=block
  );
  print([q,ellap(E,q),after_r,Vec(hits)]);
};

\\ Exhaustive closed k interval by the identical trace and group-order tests.
\\ These disjoint pieces can be run concurrently while an earlier piece runs.
split_block(q, first_k, last_k) = {
  my(E=ellinit([0,1,1,-2,0]), step=2*q^2, hits=List(), tested=0, candidates=0);
  my(checksum=0, checksum_modulus=2147483647);
  if(!isprime(q) || q<5 || q==389 || first_k<1 || first_k>last_k,error("invalid block"));
  forprimestep(r=1+step*first_k,2+step*last_k,step,
    if(r==389,next);
    tested++;
    my(a=ellap(E,r), n=r+1-a);
    checksum=(checksum*257+lift(Mod(a,checksum_modulus)))%checksum_modulus;
    if(n%q^2,next);
    candidates++;
    my(G=ellgroup(E,r));
    if(vecprod(G)!=n,error("point count and invariant factors disagree"));
    if(#G==2 && G[2]%q==0,
      listput(hits,[r,a,G,tested,candidates,checksum]);
      break
    )
  );
  print([q,first_k,last_k,tested,candidates,checksum,Vec(hits)]);
};
