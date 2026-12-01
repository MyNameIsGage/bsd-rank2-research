\\ Use Fisher's two generators in his stated order.
visible(L)={
  my(A=[1,0,0,-607,5721],F=ellinit(A),E=ellinit([1,-1,1,-8109,-279017]),q=5);
  my(P=[-10,109],Q=[-28,45]);
  if(!ellisoncurve(F,P)||!ellisoncurve(F,Q),error("bad points"));
  print("ranks ",[ellrank(E)[1..2],ellrank(F)[1..2]]);
  print("invariants ",[F.c4,F.c6,F.disc,ellglobalred(F)[1],ellglobalred(F)[3],elltors(F)[1]]);
  my(rows=vector(#L));
  for(i=1,#L,my(l=L[i],D=ellinit(A,l),w=weight(F,q,l),h=ellcard(D));
    my(H=w[4],m=h/q,T=ellmul(D,H,m));
    my(r=apply(X->elllog(D,ellmul(D,X,m),T,q),[P,Q]));
    rows[i]=[l,h,w[3],H,w[7],r,weight(E,q,l)[7]]);
  print("rows ",rows);
};
