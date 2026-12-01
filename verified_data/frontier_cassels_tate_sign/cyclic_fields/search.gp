sectionPolynomial(Q,h)={
  my(sec=section(Q,h),M=sec[3],f,disc);
  for(i=1,4,
    if(i==sec[2],next);
    f=charpoly(M[i]);f=f/content(f);disc=poldisc(f);
    if(disc,return([f,disc,i])));
  f=charpoly(sum(i=1,4,i*M[i]));f=f/content(f);disc=poldisc(f);
  if(!disc,return([]));[f,disc,0];
};

pointCertificate(row,h)={
  my(Q=forms(row),z=sectionPolynomial(Q,h),sec=section(Q,h),M=sec[3]);
  my(r=polredabs(z[1],1),K=r[1],a=r[2],v=matker(M[z[3]]-a*matid(5))[,1],s=1);
  while(v[s]==0,s++);
  my(P=sec[1]*vector(4,i,(M[i]*v)[s]/v[s])~);
  if(!isOn(Q,P) || pfValue(matrix(10,5,i,j,row[5*i-5+j]),P)!=vector(5) || h*P,error("section point certificate failed"));
  my(den=lcm(vector(5,i,denominator(content(lift(P[i]))))),now=apply(t->Vecrev(lift(t)*den),Vec(P)));
  [Vecrev(K),den,now];
};

quinticGroup(f,d)={
    my(gal=0);
    if(!polisirreducible(f),error("separable section unexpectedly reducible",f));
    forprime(p=2,29,
      if(!(pollead(f)%p) || !(d%p),next);
      my(F=factormod(f,p),degs=vecsort(vector(matsize(F)[1],j,poldegree(F[j,1]))));
      if(degs==[1,1,1,2] || degs==[2,3],gal=120;break);
      if(degs==[1,1,3],gal=if(issquare(d),60,120);break));
    if(gal,gal,polgalois(f)[1]);
};

classify(row,planes,targetSquare=0)={
  my(Q=forms(row),counts=vector(6),shortlist=List(),hits=List());
  foreach(planes,h,
    my(z=sectionPolynomial(Q,h));
    if(!#z,counts[6]++;next);
    my(f=z[1],d=z[2],gal=quinticGroup(f,d));
    my(idx=setsearch([5,10,20,60,120],gal));
    if(!idx,error("unexpected quintic Galois group",gal));counts[idx]++;
    my(rec=[abs(d),h,Vecrev(f),z[3],gal]);
    if(gal<120 || (targetSquare && issquare(targetSquare*d)),listput(hits,rec));
    if(#shortlist<6 || abs(d)<shortlist[#shortlist][1],
      listput(shortlist,rec);shortlist=List(vecsort(Vec(shortlist),1));
      if(#shortlist>6,listpop(shortlist))));
  [counts,Vec(hits),Vec(shortlist)];
};

signatures(row,planes)={
  my(Q=forms(row),pp=primes([101,253]));
  vector(#planes,i,my(z=sectionPolynomial(Q,planes[i]));
    if(!#z,[],my(d=z[2],key=1);
      foreach(pp,p,my(a=d);if(a%p==0,my(v=valuation(a,p));if(v%2,key=3*key;next);a/=p^v);
        key=3*key+if(kronecker(a,p)==1,1,2));
      [key,d,quinticGroup(z[1],d)]));
};

cyclicGenerator(f)={
  my(G=galoissplittinginit(f),S=subst(G.pol,'x,'y));
  my(H=select(h->prod(j=1,#h[2],h[2][j])==5,galoissubgroups(G)));
  if(#H!=1,error("expected unique normal order-five subgroup"));
  my(K=polredabs(galoisfixedfield(G,H[1],1)),F=nfinit(S));
  my(a=nfroots(F,f)[1],b=nfroots(F,K)[1],s=Mod(subst(galoispermtopol(G,H[1][1][1]),'x,'y),S));
  my(aut=t->subst(lift(t),'y,s),A=a);
  if(aut(b)!=b || aut(a)==a,error("wrong action"));
  for(i=1,5,A=aut(A));if(A!=a,error("cyclic automorphism order"));
  my(B=matrix(20,20,i,j,polcoef(lift(a^((j-1)%5)*b^((j-1)\5)),i-1)),target=vector(20,i,polcoef(lift(aut(a)),i-1))~);
  my(co=B^-1*target,den=denominator(content(co)));
  if(sum(i=0,4,sum(j=0,3,co[1+i+5*j]*a^i*b^j))!=aut(a),error("wrong cyclic automorphism polynomial"));
  [Vecrev(K),nfdisc(K),Vecrev(S),den,Vec(den*co)];
};
