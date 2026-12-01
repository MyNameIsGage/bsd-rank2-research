A=[1,-1,0,234,256]; E=ellinit(A);
run()={
  my(N=ellglobalred(E)[1],B=[[2,26],[-1,5],[29,161]],G=[11,31,131],weights=List(),rows=List());
  print("model ",[N,E.disc,ellglobalred(E)[3],elltors(E)[1],ellrootno(E),ellrank(E)[1..2]]);
  print("period ",Str(E.omega[1]));print("prefix ",ellan(E,1000));
  for(i=1,#G,
    my(l=G[i],C=ellinit(A,l),n=ellcard(C),H=C.gen[1],T=ellmul(C,H,n/5),z=znprimroot(l)^((l-1)/5));
    my(cs=vector(3,j,elllog(C,ellmul(C,B[j],n/5),T,5)),b=znlog(elltatepairing(C,T,H,5)^((l-1)/5),z,5));
    listput(rows,cs);listput(weights,b);
    print(Str("local",l)," ",[n,lift(znprimroot(l)),cs,b])
  );
  print("det ",lift(Mod(matdet(matrix(3,3,i,j,rows[i][j]))*1,5)));print("D ",lift(Mod(prod(i=1,#G,weights[i])*matdet(matrix(3,3,i,j,rows[i][j]))^2,5)));
  for(i=1,#G,my(n=G[i],w=2*Pi/(n*sqrt(N)),L=ceil(40/w),v=ellan(E,L),t=exp(-w),z=exp(2*Pi*I/n),f=vector(n),p=t);
    for(k=1,L,f[k%n+1]+=v[k]*p/k;p*=t);
    my(R=vector(n,j,real(sum(k=0,n-1,f[k+1]*z^((k*j)%n)))));
    my(logs=vector(n),g=znprimroot(n));
    for(k=0,n-2,logs[lift(g^k)]=k%5);
    my(total=0);
    for(a=1,(n-1)/2,my(b=lift(-1/Mod(N*a,n)),x=2*(R[a]-R[b])/E.omega[1],u=round(x));
      if(abs(x-u)>0.000001,error("direct Fourier control"));total+=logs[a]*u
    );
    print(Str("singleton",n)," ",total)
  )
};
iferr(run(),e,print(e);quit(1));print("PASS");quit(0)
