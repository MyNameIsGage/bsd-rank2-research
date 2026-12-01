require_eq(a,b,label) = if(a!=b,error(label,": got ",a," expected ",b));
rowmat(V)=matrix(#V,#V[1],i,j,V[i][j]);
tensor(v,b,m)=lift(Mod(1,m)*b*v~*v);
summaryval(I,V,b,m,d)={
  my(u=matdet(rowmat(V))%m,D=u^2*d^#b*prod(i=1,#b,b[i])%m);
  [I,I%m,u,D,if(gcd(D,m)==1,lift(Mod(I,m)/D),-1)]
};
\\ Read the big-endian radix-m cell address, then change each log to its new base.
moment(B,m,scales)={
  my(k=#scales,total=0);require_eq(#B,m^k,"cell count");
  for(n=0,#B-1,my(idx=n,w=1);
    forstep(i=k,1,-1,w*=((idx%m)*scales[i])%m;idx=idx\m);
    total+=w*B[n+1]);
  total
};
rootchanges(L,G,Gnew,m)={
  vector(#L,i,my(l=L[i],a);
    require_eq(znorder(Mod(G[i],l)),l-1,"old primitive root");
    require_eq(znorder(Mod(Gnew[i],l)),l-1,"new primitive root");
    a=znlog(Mod(Gnew[i],l),Mod(G[i],l),l-1);lift(1/Mod(a,m)))
};
bridge(L,G,B,edgeDen,cInf,ar,old,V,b,m,target)={
  my(den=edgeDen*cInf,N=moment(B,m,[1,1]));
  require_eq([N,den,N%den],[old[1],old[2],0],"moment numerator/denominator");
  my(vals=summaryval(N/den,V,b,m,1),Va=apply(r->[r[4],r[5]],ar),ba=apply(r->r[6],ar));
  my(av=summaryval(N/den,Va,ba,m,1));
  for(i=1,2,
    require_eq([ar[i][1],ar[i][3]],[L[i],G[i]],"bridge label and primitive root");
    require_eq(znorder(Mod(G[i],L[i])),L[i]-1,"primitive root");
    require_eq(tensor(V[i],b[i],m),tensor(Va[i],ba[i],m),"local weighted matrix");
    require_eq(lift(Mod(ar[i][3],L[i])^((L[i]-1)/m*ba[i])),ar[i][7],"Tate log"));
  require_eq(av[3..5],old[3..5],"bridge archive");
  require_eq(vals,target,"tame JSON");
  print("bridge ",[L,m,den,vals]);
};
quartet(indices,G,L,weights,sel,old)={
  my(V=vector(4,i,sel[indices[i]]),b=vector(4,i,weights[indices[i]]),v=summaryval(moment(G,3,[1,1,1,1]),V,b,3,1));
  my(r=matrank(Mod(1,3)*rowmat(V)),support=vector(4,i,L[indices[i]]));
  require_eq(indices,vecsort(indices, ,8),"strict support order");
  require_eq([prod(i=1,4,support[i]),r,v[3],prod(i=1,4,b[i])%3,v[4],v[1],v[2]],old,"quartet CSV");
  require_eq(v[4],v[2],"quartet prediction");
  require_eq(v[5],if(r==4,1,-1),"quartet unit quotient");
  counts[r,v[2]+1]++;listput(covered,support);v
};
basecheck(L,W,opposite,S)={
  for(i=1,#L,my(l=L[i],w=W[i],modL=Mod(1,l));
    require_eq(w[1],l,"weight prime");
    require_eq(znorder(modL*w[3]),l-1,"primitive root");
    require_eq(lift((modL*w[3])^((l-1)/3)),w[5],"cubic root");
    require_eq(w[5]^w[4]%l,w[6],"reduced Tate value");
    require_eq(lift(Mod(1,3)*(opposite[i]+S[i])),[0,0,0,0],"opposite flex"));
};
finish495(L,expected)={
  require_eq(#L,12,"number of primes");
  require_eq(#Set(Vec(covered)),binomial(#L,4),"distinct supports");
  require_eq(#covered,495,"grid count");
  require_eq(counts,[0,0,0;5,0,0;209,0,0;0,139,142],"ranks and digits");
  require_eq([sum(i=1,4,counts[i,1]),counts[4,2],counts[4,3],vecsum(Vec(counts[4,]))],expected,"tame JSON census");
  print("quartet rows ",#covered,"; rank by digits matrix ",counts);
};
fullhist(ms,E,L,G)={
  my(n=prod(i=1,#L,L[i]),q=5,cInf=if(E.disc>0,2,1),bins=vector(q^2),units=0);
  my(logs=vector(2,i,my(l=L[i],g=G[i],r=1,v=vector(l));for(j=0,l-2,v[r]=j%q;r=r*g%l);v));
  for(a=1,(n-1)\2,if(gcd(a,n)==1,
    my(idx=1+q*logs[1][a%L[1]]+logs[2][a%L[2]]);
    bins[idx]+=2*mseval(ms[1],ms[2],[oo,a/n])/cInf;units+=2));
  require_eq(units,eulerphi(n),"paired cusp coverage");bins
};
visible(B,m,L,G,Gnew,V0,b0,V,b,transport,adapt,target)={
  my(scale=rootchanges(L,G,Gnew,m),rows=apply(v->lift(Mod(1,m)*v*adapt),V0));
  for(i=1,#L,require_eq(tensor(V[i],b[i],m),tensor(rows[i],b0[i]*scale[i],m),"visible local form"));
  my(vals=summaryval(moment(B,m,scale),V,b,m,transport));
  require_eq(vals,target,"visible moment and denominator");
  print("visibility ",[L,Gnew,scale,vals]);
};
