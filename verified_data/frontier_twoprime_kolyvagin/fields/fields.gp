E = ellinit([0,1,1,-2,0]);
globalP = [0,0]; globalQ = [1,0];

\\ Reduction on a smooth integral model, including denominator primes.
reducept(F, T, ell) = {
  if (T == [0] || denominator(T[1]) % ell == 0, return([0]));
  my(R = T * Mod(1,ell));
  if(!ellisoncurve(F,R),error("bad reduction"));
  return(R);
}

covector(F, ord, ell, q) = {
  my(M = ord/q, A = ellmul(F,reducept(F,globalP,ell),M), B = ellmul(F,reducept(F,globalQ,ell),M));
  if(A == [0], return([0,if(B==[0],0,1)]));
  for(i=0,q-1, if(ellmul(F,A,i)==B,return([1,i])));
  error("unexpected noncyclic local image");
}

run(D,q,bound) = {
  my(ED = ellinit(elltwist(E,D)), ranks=ellrank(ED), pts=ranks[4], U, symbol=kronecker(D,389), h=qfbclassno(D));
  print("META|",D,"|",h,"|",symbol,"|",ranks[1..2],"|",ED[1..5],"|",elltors(ED)[1]);
  if(symbol!=1 || gcd(q,389*D*h)!=1,return());
  if(ranks[1..2]!=[1,1],error("rank one required for twist test"));
  if(#pts==0,pts=[ellheegner(ED)]);
  U=ellsaturation(ED,pts,20)[1];
  if(U==[0] || !ellisoncurve(ED,U),error("no twist point"));
  print("POINT|",U);
  forprime(ell=3,bound,
    if(ell==q || ell==389 || kronecker(D,ell)!=-1 || (ell+1)%q, next);
    my(a=ellap(E,ell)); if(a%q,next);
    my(F=ellinit(E,ell), TW=ellinit(ED,ell), n=ellcard(F), m=ellcard(TW));
    if(n!=ell+1-a || m!=ell+1+a,error("wrong reductions"));
    my(A=ellgroup(F),B=ellgroup(TW));
    if((#A>1 && A[2]%q==0) || (#B>1 && B[2]%q==0),error("q-Sylow not cyclic"));
    my(L=covector(F,n,ell,q), u=reducept(TW,U,ell), s=ellorder(TW,u));
    my(tminus=(ellmul(TW,u,m/q)!=[0]));
    if(tminus!=(valuation(s,q)==valuation(m,q)),error("twist order criterion"));
    print("ROW|",ell,"|",a,"|",valuation(gcd(ell+1,a),q),"|",n,"|",m,"|",L[1],"|",L[2],"|",s,"|",tminus);
  );
}
