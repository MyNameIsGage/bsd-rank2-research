\\ Same residue characteristic and a Tamagawa-unit reference on 389a1.
run()={
  my(E=ellinit([0,1,1,-2,0]),L=[41,61],q=5,P=[[0,0],[1,0]],M,S);
  [M,S]=msfromell(E,1);
  my(A=matrix(2,2),logs=vector(2),gens=vector(2));
  for(i=1,2,my(l=L[i],D=ellinit(E[1..5],l),G=D.gen[1],g=lift(znprimroot(l)),n=D.cyc[1]);
    gens[i]=g;
    my(H=ellmul(D,G,n/q));
    for(j=1,2,A[i,j]=elllog(D,ellmul(D,P[j],n/q),H,q));
    my(v=1,s=vector(l));
    for(j=0,l-2,s[v]=j%q;v=v*g%l);logs[i]=s
  );
  my(n=L[1]*L[2],mixed=0);
  for(a=1,(n-1)\2,if(a%L[1] && a%L[2],mixed+=2*logs[1][a%L[1]]*logs[2][a%L[2]]*mseval(M,S,[oo,a/n])));
  print("control ",[ellglobalred(E)[3],L,gens,Vec(A[1,]),Vec(A[2,]),matdet(A)%q,mixed,lift(Mod(mixed/2,q))]);
  print("PASS")
};
iferr(run(),e,print(e);quit(1));quit(0)
