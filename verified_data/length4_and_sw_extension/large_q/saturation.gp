prove(q)={
  my(E=ellinit([0,1,1,-2,0]), first=[],hits=0,tested=0);
  for(k=1,150,
    my(center=k*q,limit=2*sqrtint(center)+6);
    forprime(l=max(5,center-limit),center+limit,
      if(l==389||l==q,next);tested++;
      if(l+1-ellap(E,l)!=center,next);
      my(F=ellinit([0,1,1,-2,0],l),A=ellmul(F,[0,0],k),B=ellmul(F,[1,0],k),v);
      if(ellcard(F)!=center,error("cardinality mismatch"));
      if(A==[0] && B==[0],next);
      if(A==[0],v=[0,1],v=[1,elllog(F,B,A,q)];if(ellmul(F,A,v[2])!=B,error("log mismatch")));
      hits++;print([q,l,center,k,v,lift(A),lift(B)]);
      if(#first==0,first=v,if((first[1]*v[2]-first[2]*v[1])%q,print(["transverse",tested,hits]);return()))
   ));
  error("no transverse pair in scan")
};
iferr(prove(eval(getenv("AUDIT_PRIME"))),e,print(e);quit(1));quit
