\\ Direct all-numerator checks, including the first zero preceding a witness.
\\ PARI computes each rational path separately, without the exported Manin
\\ table, Fricke folding, exponent reflection or the native kernel.
check(M,phi,q,r,expected) = {
  my(g=lift(znprimroot(r)), bins=vector(q), a=1);
  for(j=0,r-2,
    bins[1+j%q]+=mseval(M,phi,[oo,a/r]);
    a=(a*g)%r
  );
  if(a!=1 || bins!=expected, error("all-unit plus bins disagree"));
  my(h=lift(Mod(sum(i=0,q-1,binomial((-i)%q,2)*bins[1+i]),q)));
  print("q=",q," r=",r," g=",g," all-unit bins=",bins," h=",h)
};

check_fricke(M,phi,r) = {
  my(g=znprimroot(r), exponents=[0,1,2,37,1234567,(r-1)\4]);
  for(i=1,#exponents,
    my(a=lift(g^exponents[i]),b=lift(-1/Mod(389*a,r)));
    if(mseval(M,phi,[oo,a/r])!=mseval(M,phi,[oo,b/r]),
       error("Fricke symmetry at a large denominator"))
  );
  print("Fricke pairs checked directly at r=",r)
};

run() = {
  my(E=ellinit([0,1,1,-2,0]), M,phi);
  [M,phi]=msfromell(E,1);
  if(E.disc!=389 || denominator(phi)!=1, error("curve or plus symbol"));
  check(M,phi,5,13001,[2,12,-28,12,2]);
  check(M,phi,5,116201,[-10,156,-10,-68,-68]);
  check(M,phi,7,38711,[12,12,-2,-10,0,-10,-2]);
  for(i=1,3,check_fricke(M,phi,[454927052537,469024668227,354132545293][i]))
};
iferr(run(),e,print("ERROR ",e);quit(1));
quit(0)
