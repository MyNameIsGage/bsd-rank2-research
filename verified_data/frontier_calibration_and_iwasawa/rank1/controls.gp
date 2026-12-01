\\ Independent point reductions, prefix of Hecke coefficients, and high precision
\\ direct Fricke cusp sums at every proper length-one support.
A=[1,-1,0,-672055191,-6705708066275]; E=ellinit(A); P=[-14967,7490];
controls()={
  my(N=ellglobalred(E)[1],p0=E.omega[1],pr=[11,31,131]);
  print("minimal_twist ",[ellminimaltwist(E,1),ellglobalred(elltwist(E,-3))[1]]);
  print("image ",[ellap(E,7),elllocalred(E,13)[2],valuation(E.disc,13)]);
  print("point_on_curve ",ellisoncurve(E,P));
  for(i=1,#pr,my(l=pr[i],C=ellinit(A,l),G=ellmul(C,P,ellcard(C)/5));print("point ",[l,lift(G)]));
  print("ap5 ",ellap(E,5));
  print("prefix ",ellan(E,1000));
  for(i=1,#pr,my(n=pr[i],h=2*Pi/(n*sqrt(N)),L=ceil(40/h),v=ellan(E,L),t=exp(-h),z=exp(2*Pi*I/n),f=vector(n),p=t);
    for(k=1,L,f[k%n+1]+=v[k]*p/k;p*=t);
    my(R=vector(n,j,real(sum(k=0,n-1,f[k+1]*z^((k*j)%n)))));
    my(logs=vector(n),g=znprimroot(n));
    for(k=0,n-2,logs[lift(g^k)]=k%5);
    my(D=0,rows=List());
    for(a=1,(n-1)/2,my(b=lift(-1/Mod(N*a,n)),raw=(R[a]-R[b])/p0,paired=round(raw));
      if(abs(raw-paired)>0.000001,error("direct Fourier error"));
      if(a<=6,listput(rows,[a,b,paired]));D+=logs[a]*paired
    );
    print("direct ",[n,L,D,Vec(rows)])
  )
};
controls();print("PASS");quit;
