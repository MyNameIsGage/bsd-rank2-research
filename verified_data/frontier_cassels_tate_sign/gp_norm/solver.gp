\\\\ Construct an integral absolute presentation for the actual target field L.
absModel(embeddings)={
  my(q24=Polrev(f24,'z),w=Mod('z,q24));
  my(d=subst(Polrev(sqrtD[2],'z),'z,w)/sqrtD[1],b=Mod('y,'y^2-(d+1)*'y/2+50*d+217));
  if(d^2!=13,error("quadratic gluing"));
  my(gen=w+b,co=t->vector(48,i,my(h=t);if(type(t)=="t_POLMOD" && variable(t)=='y,h=polcoef(lift(t),(i-1)\24,'y),if(i>24,h=0));polcoef(lift(h),(i-1)%24,'z))~);
  my(B=matrix(48,48),v=1);for(i=1,48,B[,i]=co(v);v*=gen);
  if(matrank(B)!=48,error("not primitive in degree 48"));
  my(Q48=Polrev(concat(Vec(-matsolve(B,co(v))),1),'x));
  if(denominator(Q48)!=1,error("not integral in degree 48"));
  print("degree-48 equation constructed");
  my(fq=Polrev(f5,'x));
  if(!embeddings,return([polcompositum(Q48,fq,2)]));
  my(wp=Polrev(Vec(matsolve(B,co(w))),'x),bp=Polrev(Vec(matsolve(B,co(b))),'x));
  my(join=polcompositum(Q48,fq,3),Q=join[1],bb=subst(bp,'x,join[2]),ww=subst(wp,'x,join[2]),aa=join[3]);
  if(poldegree(Q)!=240 || subst(q24,'z,ww) || subst(fq,'x,aa),error("degree-240 presentation"));
  my(dd=subst(Polrev(sqrtD[2],'z),'z,ww)/sqrtD[1]);
  if(bb^2-(dd+1)*bb/2+50*dd+217,error("degree-240 embedding"));
  print("absolute target degree ",poldegree(Q),", coefficient bits ",logint(normlp(Q,oo),2)+1);
  [Q,ww,bb,aa];
};
solveNorm()={
  print("starting degree-240 presentation");
  my(A=absModel(0),q240=subst(A[1],'x,'y),ext=Polrev(fx,'x));
  if(poldegree(q240)!=240,error("wrong absolute degree"));
  print("starting rnfisnorminit for degrees 1200 over 240");
  my(S=rnfisnorminit(q240,ext,1));
  print("norm solver initialized");
  A=absModel(1);if(subst(A[1],'x,'y)!=q240,error("incompatible absolute presentations"));
  my(ww=A[2],bb=A[3],aa=A[4],B=[1,bb],v=0);
  forstep(i=4,0,-1,v=v*aa+sum(j=0,1,B[j+1]*subst(Polrev(rhs[2][1+48*i+24*j..24+48*i+24*j],'z),'z,ww)));
  my(c=Mod(subst(lift(v/rhs[1]),'x,'y),q240),result=rnfisnorm(S,c));
  if(result[2]!=1,error("no certified preimage returned"));
  if(norm(Mod(result[1],ext))!=c,error("returned preimage verification failed"));
  print("certified preimage ",result[1]);
};
iferr(solveNorm();print("PASS"),err,print(err);quit(1));quit;
