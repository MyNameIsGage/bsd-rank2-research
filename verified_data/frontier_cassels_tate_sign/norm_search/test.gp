splitPrimes(fc,f)={
  my(P=List());forprime(p=2,1500000,if(p%5!=1,next);
    if(#polrootsmod(Polrev(fc),p)==5 && #polrootsmod(Polrev(f),p)==5,listput(P,p);if(#P==2,break)));
  if(#P!=2,error("two split primes not found"));Vec(P);
};

firstDiff(ac,r,s)=vector(2,k,sum(i=0,4,sum(j=0,3,ac[k][2][1+i+5*j]*r^i*s^j))/ac[k][1]);
atSecond(fc,a,b)=sum(i=0,4,sum(j=0,3,fc[2][1+i+5*j]*a^i*b^j))/fc[1];

trial(E,r,s,t,a,b,Ds,Us,nextD)={
  my(v=List());foreach([0,a,-a,b,-b,a+b,a-b,a*b],e,for(k=-2,2,listput(v,r+e+k)));
  foreach([r+a*s,r+b*s,r*s+a,r*t+b,r^2+a,r^2+b],z,listput(v,z));
  foreach(Ds,D,foreach(Us,U,
    if(U==[0] || D==[0] || nextD==[0],return([]));
    my(plus=elladd(E,D,U),minus=ellsub(E,D,U));if(plus==[0] || minus==[0],return([]));
    my(dx=U[1]-D[1],dy=U[2]-D[2],dd=2*D[2]+E.a1*D[1]+E.a3,dn=3*D[1]^2+2*E.a2*D[1]+E.a4-E.a1*D[2]);
    my(line=(nextD[2]-D[2])*dx-(nextD[1]-D[1])*dy);
    foreach([D[1],D[2],plus[1],plus[2],minus[1],minus[2],dx,dy,dn*dx-dy*dd,dd*dx,line],u,listput(v,u))));
  Vec(v);
};

rankCert(rows,labels)={
  my(B=matrix(#rows,#rows[1],i,j,Mod(rows[i][j],5)),m=matsize(B)[2],C=vecextract(B,(1<<#rows)-1,[1..m-1]));
  my(rc=matrank(C),rb=matrank(B),w=[],lifted=[]);
  if(rc<rb,
    my(L=matker(C~));for(j=1,matsize(L)[2],my(n=L[,j]~*B[,m]);if(n,w=Vec(lift(L[,j]/n));break)));
  if(#w && (C~*w~!=vector(m-1)~ || w*B[,m]!=1),error("bad dual certificate"));
  if(rc==rb,lifted=Vec(lift(matinverseimage(C,B[,m]))));
  [rc,rb,w,lifted];
};

normRank(p,fc,ac,wpoly,co,K4,f,tc,scalar,auto,factorMode=0)={
  my(E=ellinit([1,-1,1,-8109,-279017],p),R0=Vec(polrootsmod(Polrev(fc),p)),aa=Vec(polrootsmod(Polrev(f),p)));
  my(rr=znprimroot(p)^((p-1)/5),logs=Map());for(i=0,4,mapput(logs,lift(rr^i),i));
  my(dlog=t->mapget(logs,lift(t^((p-1)/5))),all=List(),labels=List(),dropped=List(),cert=vector(145,i,[]));
  my(parts=[[1,1,1,1,1],[1,1,1,2],[1,1,3],[1,2,2],[1,4],[2,3],[5]]);
  for(n=0,23,
    my(perm=concat(1,Vec(numtoperm(4,n))+vector(4,i,1)),R=vector(5,i,R0[perm[i]]));
    my(w=sum(i=1,5,R[i]*R[i%5+1]^2),F=apply(z->subst(Polrev(z[2]),x,w)/z[1],co),d=F[6]);
    if(subst(Polrev(wpoly),x,w)!=0 || d^2!=13,error("fixed field embedding"));
    my(bb=Vec(polrootsmod(x^2-(1+d)*x/2+50*d+217,p)));if(#bb!=2,error("second embeddings"));
    my(B=matrix(5,5,i,j,if(i==j,[0],firstDiff(ac,R[i],R[j]))),Ds=vector(5,i,0));
    for(i=1,5,my(sumH=[0]);for(j=1,5,sumH=elladd(E,sumH,B[i,j]));Ds[i]=[B[i,i%5+1],B[i,(i+1)%5+1],sumH]);
    foreach(bb,b,foreach(aa,a,
      my(sa=atSecond(auto,a,b),T=apply(z->atSecond(z,a,b),tc),ST=apply(z->atSecond(z,sa,b),tc),Us=[T,ST,elladd(E,T,ST)]);
      my(c=sum(i=0,4,sum(j=0,1,sum(k=0,23,scalar[2][1+k+24*j+48*i]*w^k*b^j*a^i)))/scalar[1]);
      my(ft=F[1]+F[2]*T[1]+F[3]*T[2]+F[4]*T[1]^2+F[5]*T[1]*T[2]);
      if(c*ft!=1,error("wrong compatible scalar embedding"));
      my(V=vector(145,i,1),orbit=vector(5),bad=0);
      for(i=1,5,my(js=i%5+1,ks=(i+1)%5+1,U=trial(E,R[i],R[js],R[ks],a,b,Ds[i],Us,B[js,ks]));
        if(!#U,bad=1;break);if(#U!=#V,error("column enumeration"));V=vecprod2(V,U);orbit[i]=U);
      if(bad || vecprod(V)==0,listput(dropped,[n,lift(b),lift(a)]);next);
      listput(labels,[n,lift(b),lift(a)]);
      if(!factorMode,listput(all,concat(apply(dlog,V),dlog(c))),
        my(kinds=vector(#V));for(j=1,#V,
          my(P=prod(i=1,5,'x-orbit[i][j])-c,D=factormod(P,p),degrees=List());
          for(k=1,matsize(D)[1],for(m=1,D[k,2],listput(degrees,poldegree(D[k,1]))));
          my(pattern=vecsort(Vec(degrees)),which=select(t->parts[t]==pattern,[1..7]));if(#which!=1,error("unknown factor type",pattern));kinds[j]=which[1];
          if(kinds[j]==7 && !#cert[j],cert[j]=[#labels-1,lift(c),vector(5,i,lift(orbit[i][j])),Vecrev(lift(P))]));
        listput(all,kinds)))));
  if(factorMode,return([p,Vec(labels),Vec(all),cert]));
  my(rows=Vec(all),rate=rankCert(rows,Vec(labels)));
  [p,lift(rr),Vec(labels),Vec(dropped),rows,rate];
};

vecprod2(v,w)=vector(#v,i,v[i]*w[i]);
