solveReduced()={
  my(q=Polrev(fld,'y),ext=Polrev(rel,'x),t=Mod('y,q));
  my(c0=subst(Polrev(num,'y),'y,t)/(den*subst(deriv(q,'y),'y,t)));
  if(poldegree(q)!=120 || poldegree(ext)!=5 || !c0,error("reduced norm inputs"));
  print("degree-120 absolute field and fixed scalar loaded");
  print("starting rnfisnorminit for degrees 600 over 120, Galois flag 0");
  my(S=rnfisnorminit(q,ext,0));
  print("norm solver initialized");
  my(res=rnfisnorm(S,c0));
  if(res[2]!=1,error("no preimage returned"));
  if(norm(Mod(res[1],ext))!=c0,error("incorrect reduced norm"));
  print("certified fixed-field preimage ",res[1]);
};
iferr(solveReduced();print("PASS"),err,print(err);quit(1));quit;
