\\ For these nonanomalous or anomalous good ordinary primes only the global
\\ restriction kernel matters in the upper bound; no height is used.
E=ellinit([0,1,1,-2,0]);
F=ellinit([0,-7,7,-98,-98]);
run()={
  my(q=coefficient,v=ellpadiclambdamu(E,q,-7));
  print("invariants ",[q,ellap(E,q),ellap(F,q),v]);
  print("base_invariants ",[q,ellpadiclambdamu(E,q)]);
  if(v!=[1,0] || ellap(E,q)%q==0,error("twist upper bound unavailable"));
  my(first=[],j=0);
  forprime(l=3,300000,
    if(l%q!=q-1 || kronecker(-7,l)!=-1 || l==389,next);
    my(a=ellap(E,l)); if(a%q,next);
    my(C=ellinit(E[1..5],l),T=ellinit(F[1..5],l));
    my(U=ellmul(T,[16,22],(l+1+a)/q)); if(U==[0],next);
    my(P=ellmul(C,[0,0],(l+1-a)/q),Q=ellmul(C,[1,0],(l+1-a)/q),row);
    if(P==[0] && Q==[0],next);
    if(P==[0],row=[0,1],row=[1,elllog(C,Q,P,q)]);
    if(!#first || (first[1]*row[2]-first[2]*row[1])%q,
      print("reference ",[q,l,a,row,lift(U)]);
      if(j,return(1));first=row;j=1
    )
  );
  error("cap reached before independent detectors")
};
iferr(run(),e,print(e);quit(1));
quit(0);
