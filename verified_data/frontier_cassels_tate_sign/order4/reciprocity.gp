edgePair(co,r,s)=vector(2,k,sum(i=0,4,sum(j=0,3,co[k][2][1+i+5*j]*r^i*s^j))/co[k][1]);
atPoint(F,P)=F*[1,P[1],P[2],P[1]^2,P[1]*P[2]]~;
exactRec()={
  my(w=Mod('z,Polrev(f24,'z)),d=atW(sqrtD,w),b=Mod('y,'y^2-(d+1)*'y/2+50*d+217),a=Mod('x,Polrev(second,'x)*b^0));
  my(c=atWBA(scalar,w,b,a),n=norm(c),pk=packVector(coordsInTower(n,[24,2],['z,'y])));
  my(vs=[varlower("r0")]);for(i=1,3,vs=concat(vs,varhigher(Str("r",i),vs[i])));
  my(R=towerRoots(first,vs),h=sum(i=1,5,R[i]*R[i%5+1]^2),delta=prod(i=1,4,prod(j=i+1,5,R[i]-R[j]))/sqrtint(poldisc(Polrev(first))/13));
  if(delta^2!=13 || atW(sqrtD,h)!=delta,error("glued quadratic field"));
  my(B=varhigher("b2",vs[4]),bb=Mod(B,B^2-(delta+1)*B/2+50*delta+217));
  my(F=apply(v->subst(Polrev(v[2],'x),'x,bb)/v[1],FY),prodRev=prod(i=1,5,atPoint(F,edgePair(AX,R[i],R[i%5+1]))));
  my(emb=sum(i=0,1,sum(j=0,23,pk[2][1+j+24*i]*h^j*bb^i))/pk[1]);
  if(emb*prodRev!=1,error("failed reciprocity of the signed scalar norms"));pk;
};
fromEdges(E,A)={
  my(M=matrix(5,5),t=[0]);for(i=1,5,my(P=ellneg(E,A[i]));M[i,]=[1,P[1],P[2],P[1]^2,P[1]*P[2]];t=elladd(E,t,A[i]));
  my(v=matker(M));if(t!=[0] || #Set(A)!=5 || matsize(v)[2]!=1 || !v[5,1],error("orbit frame"));
  Vec(-v[,1]/v[5,1]);
};
other(p)={
  my(R=polrootsmod(Polrev(f8),p),S=polrootsmod(Polrev(f2),p),E=ellinit([1,-1,0,-672055191,-6705708066275],p));
  if(#R!=5 || #S!=5,error("bad prime"));
  my(out=List());for(i=1,4,for(j=1,4,
    my(A=vector(5,l,edgePair(e8,R[l],R[1+(l-1+i)%5])),B=vector(5,l,edgePair(e2,S[l],S[1+(l-1+j)%5])));
    my(F=fromEdges(E,A),G=fromEdges(E,B),v=1/prod(l=1,5,atPoint(F,B[l])),u=1/prod(l=1,5,atPoint(G,A[l])));
    if(v!=u,error("secondary reciprocity"));listput(out,lift(v))));
  [p,Vec(out)];
};
absoluteCompare()={
  my(rev=rsign*prod(i=1,#rnum,rnum[i][1]^rnum[i][2])/prod(i=1,#rden,rden[i][1]^rden[i][2]),n=rden[#rden][1]);
  my(q=(absforward[1]/absforward[2])/rev^6,r=2^8*7^2*13*19^2);
  if(q!=r^60,error("rational norm relation"));
  my(f=factor(n,3*10^6),out=List());
  for(i=1,matsize(f)[1],my(v=f[i,1],d=1);if(!isprime(v),
    foreach([10^4,10^5,10^6],k,my(a=Mod(2,v));forprime(p=2,k,a=a^p^logint(k,p));my(g=gcd(lift(a)-1,v));if(g>1 && g<v,d=g;break)));
    if(d==1,listput(out,[v,f[i,2],isprime(v)]),listput(out,[d,f[i,2],isprime(d)]);listput(out,[v/d,f[i,2],isprime(v/d)])));
  [r,n,Vec(out)];
};
