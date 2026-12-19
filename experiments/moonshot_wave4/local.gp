setrand(1);
localcheck(V,q,r)={
  my(E=ellinit(V),G=ellglobalred(E),N=G[1],a=ellap(E,q),v,b,irred=[],mult=[]);
  if(!isprime(q)||!isprime(r)||q<5||(r-1)%q||N%q==0||N%r==0||G[3]%q==0||(q+1-a)%q==0,error("bad primes"));
  for(i=1,#G[4][,1],
    v=G[4][i,1];b=valuation(E.disc,v);
    if(G[4][i,2]==1 && b%q,mult=[v,b];break)
  );
  forprime(p=2,500,if(N%p && q!=p,
    b=ellap(E,p);
    if(kronecker(b^2-4*p,q)==-1,irred=[p,b,b^2-4*p];break)
  ));
  if(!#irred || !#mult,error("image"));
  print("N q r rank a_q #Eq Tam multiplicative(v,ord) irreducible(p,ap,D) local_group ",[N,q,r,ellrank(E)[1..2],a,q+1-a,G[3],mult,irred,ellgroup(ellinit(V,r))]);
};
localcheck([1,-1,0,-79,289],157,1571);
localcheck([0,0,1,-7,6],661,3967);
localcheck([1,0,1,-20,30],1553,9319);
localcheck([0,0,1,-1,6],2909,52363);
localcheck([0,1,1,-146,636],21433,85733);
localcheck([1,-1,0,-672055191,-6705708066275],5,11);
localcheck([0,1,0,-25,39],11,23);
localcheck([0,1,1,-1373,19131],43,173);
print("END-LOCAL");
