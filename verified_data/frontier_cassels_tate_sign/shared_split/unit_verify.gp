verifyUnitsData(L,ps,SL,us)={
  my(v=apply(u->expandGlobal(L,u),us),outside=Set([]),tags=List());
  for(j=1,#us,my(u=us[j],prs=Set([]));
    for(i=1,matsize(u)[1],my(N=abs(nfeltnorm(L,u[i,1])),fs=factor(numerator(N)*denominator(N)));
      for(k=1,matsize(fs)[1],my(p=fs[k,1]);if(!isprime(p),error("nonprime factor"));if(!setsearch(ps,p),prs=setunion(prs,[p]))));
    foreach(prs,p,foreach(idealprimedec(L,p),w,
      if(sum(i=1,matsize(u)[1],u[i,2]*nfeltval(L,u[i,1],w))!=0,error("not an S-unit"))));
    outside=setunion(outside,prs)
  );
  my(M=matrix(0,#us),rank=0);
  forprime(p=3,20000,
    if(setsearch(ps,p),next);
    foreach(idealprimedec(L,p),w,
      if(sum(j=1,#v,nfeltval(L,v[j],w)!=0),next);
      my(md=nfmodprinit(L,w),vals=vector(#v,j,Mod(1-issquare(nfmodpr(L,v[j],md)),2)),T=matconcat([M;Mat(vals)]));
      if(matrank(T)>rank,rank++;M=T;listput(tags,[p,w[3],w[4],lift(vals)]));if(rank==#us,break(2))
    )
  );
  if(rank!=#us||rank!=L.sign[1]+L.sign[2]+#SL,error("S-unit basis incomplete"));
  print("signature ",L.sign," allowed prime ideals ",#SL," S-unit dimension ",rank);
  print("outside rational primes of any factor with formally cancelling valuations ",outside);
  print("independent residue characters [p,e,f,quadratic nonresidue bits] ",Vec(tags));
  1
};
