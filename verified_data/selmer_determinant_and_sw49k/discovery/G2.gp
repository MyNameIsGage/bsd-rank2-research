\\ Full 5-adic leading term and a prescribed transverse analytic derivative on 1141a1.
logs(l,g)={my(T=vector(l),v=1);for(i=0,l-2,T[v]=i%5;v=v*g%l);T};
g2()={
  my(E=ellinit([1,0,0,-27,94]),p=5,N=ellglobalred(E),P=[[9,20],[23,97]],rk=ellrank(E),F=ellap(E,p));
  my(om=if(E.disc>0,2,1),M,S);
  [M,S]=msfromell(E,1);
  print("geometry ",[E.disc,N[1],N[3],elllocalred(E,163)[2],rk[1],rk[2],elltors(E)[1],F,om,ellap(E,2)]);
  my(V=matrix(2,2),L=[71,311],orders=vector(2),G=vector(2),ts=vector(2));
  for(i=1,2,my(l=L[i],A=ellinit(E[1..5],l),h=ellcard(A),U=ellmul(A,A.gen[1],h/p));
    if(U==[0]||ellorder(A,U)!=p,error("bad local generator"));
    orders[i]=h;G[i]=lift(znprimroot(l));ts[i]=logs(l,G[i]);
    for(j=1,2,V[i,j]=elllog(A,ellmul(A,P[j],h/p),U,p))
  );
  print("local ",[L,orders,G,Vec(V[1,]),Vec(V[2,]),matdet(V)%p]);
  my(n=prod(i=1,2,L[i]),tot=0);
  for(a=1,(n-1)\2,if(a%L[1] && a%L[2],
    my(j=ts[1][a%L[1]],k=ts[2][a%L[2]]);
    if(j*k,tot+=2*j*k*mseval(M,S,[oo,a/n]))));
  print("tame ",[n,tot,lift(Mod(tot/om,p))]);
  my(R=vector(2,i,ellpadicregulator(E,p,6+i,P)/log(1+p+O(p^15))^2));
  print("regulator ",vector(2,i,[valuation(R[i],p),padicprec(R[i],p),lift(Mod(lift(R[i]),p^5))]));
  \\ mod 5^h with j fixed mod 5^h at depth h+1; log digit from residue u / its Teichmuller part.
  for(h=2,5,my(m=p^(h+1),ring=p^h,alpha=0);
    for(z=1,ring-1,if(z%p && (z^2-F*z+p)%ring==0,alpha=z;break));
    if(!alpha,error("ordinary root"));
    my(jtab=vector(m),c=Mod(0,ring),generator=Mod(1+p,m));
    for(t=1,p-1,my(teich=Mod(t,m)^(p^h));
      for(j=0,ring-1,jtab[lift(teich*generator^j)]=j));
    for(u=1,m-1,if(u%p,my(j=jtab[u],fine=mseval(M,S,[oo,u/m]),parent=mseval(M,S,[oo,(u%(m/p))/(m/p)]));
      c+=binomial(j,2)*(Mod(alpha,ring)^(-h-1)*fine-Mod(alpha,ring)^(-h-2)*parent)/om));
    print("cyclotomic",ring," ",[m,alpha,lift(c),if(c==0,-1,valuation(lift(c),p))])
  );
  print("PASS")
};
iferr(g2(),e,print(e);quit(1));quit(0)
