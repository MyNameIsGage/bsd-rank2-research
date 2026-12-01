\\ GP routines for the mixed moment and for its independent finite-field denominator.
leastroot(l)={
  my(g=2); while(znorder(Mod(g,l))!=l-1,g++); g
};
logtable(l,g,m)={
  my(v=vector(l),u=1);
  for(j=0,l-2,v[u]=j%m;u=(u*g)%l);
  if(u!=1 || znorder(Mod(g,l))!=l-1,error("invalid generator"));
  v
};
direct(A,L,m,G)={
  my(E=ellinit(A), s=msfromell(E,1), n=prod(i=1,#L,L[i]), omega=if(E.disc>0,2,1));
  my(logs=vector(#L,i,logtable(L[i],G[i],m)), mixed=0,units=0);
  for(a=1,n-1, if(gcd(a,n)==1,
    my(w=prod(i=1,#L,logs[i][a%L[i]]));
    if(w,mixed+=w*mseval(s[1],s[2],[oo,a/n]));units++));
  if(units!=eulerphi(n),error("incomplete unit sum"));
  print([units,omega,mixed/omega])
};
localrow(A,points,m,l,g)={
  my(E=ellinit(A,l),h=ellcard(E),p=factor(m)[1,1],H,T,ys,found=0);
  if((l-1)%m || h%m || (#E.cyc>1 && E.cyc[2]%p==0),error("invalid local quotient"));
  for(x=0,l-1,ys=vecsort(lift(ellordinate(E,Mod(x,l))));
    for(j=1,#ys,H=[Mod(x,l),Mod(ys[j],l)];T=ellmul(E,H,h/m);
      if(ellorder(E,T)==m,found=1;break(2))));
  if(!found,error("missing local generator"));
  my(z=Mod(g,l)^((l-1)/m),t=elltatepairing(E,T,H,m)^((l-1)/m));
  my(b=znlog(t,z,m),row=apply(P->elllog(E,ellmul(E,P,h/m),T,m),points));
  if(gcd(b,m)!=1,error("degenerate weight"));
  [l,g,h,lift(H),lift(T),lift(t),b,row]
};

\\ Independent check of the paired/full period at conductor 11 on 196794cd1.
single196()={
  my(E=ellinit([1,-1,0,-672055191,-6705708066275]),N=196794,n=11);
  my(h=2*Pi/(sqrt(N)*n),K=ceil(41/h),a=ellan(E,K),z=exp(2*Pi*I/n),d=exp(-h));
  my(s=vector(n-1),logv=logtable(n,2,5),om=E.omega[1],pairs=vector(5),total=0);
  for(j=1,n-1,my(w=d*z^j,t=w);for(k=1,K,s[j]+=a[k]*real(t)/k;t*=w));
  for(j=1,5,my(b=lift(-1/Mod(N*j,n)),x=(s[j]-s[b])/om);pairs[j]=round(x);
    if(abs(x-pairs[j])>10^(-9),error("failed Fourier tolerance"));
    total+=logv[j]*pairs[j]);
  print([K,pairs,total,2*total,round(10^16*om),if(E.disc>0,2,1)])
};
