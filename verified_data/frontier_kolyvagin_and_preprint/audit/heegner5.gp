\\ Section 2.3 of arXiv:0707.0032v1 gives the sextic and the ordinate.
evalat(a,s)=subst(lift(a),'y,s);
act(P,s)=if(#P==1,[0],[evalat(P[1],s),evalat(P[2],s)]);
\\ Exact division: roots of the x-coordinate map followed by the curve and y checks.
hasthird(nf,E,P)={
  my(U=ellxn(E,3), roots=nfroots(nf,U[1]-P[1]*U[2]));
  for(i=1,#roots,my(t=roots[i], rhs=t^3+t^2-2*t);
    my(ys=nfroots(nf,x^2+x-rhs));
    for(j=1,#ys,if(ellmul(E,[t,ys[j]],3)==P,return(1))));
  return(0)
};
audit()={
  my(f=y^6+10/7*y^5-867/49*y^4-76/245*y^3+3148/35*y^2-25944/245*y+48771/1225);
  my(cd=polcompositum(f,y^2+7,1)[1], L=cd[1], a=cd[2], d=cd[3]);
  my(red=polredbest(L,1), u=red[2], M=red[1], nf=nfinit(M));
  a=evalat(a,u); d=evalat(d,u);
  my(b=d*(280/7761*a^5+1030/7761*a^4-12305/36218*a^3-10099/15522*a^2+70565/54327*a-33814/36218)-1/2);
  my(E=ellinit([0,1,1,-2,0]), H=[a,b], G=nfgaloisconj(nf), j=Mod(y,M), s=0);
  if(poldegree(M)!=12 || !ellisoncurve(E,H),error("invalid JLS input"));
  for(i=1,#G,my(v=Mod(G[i],M));if(evalat(d,v)!=d,next);
    my(k=1,w=v);while(w!=j,w=evalat(w,v);k++);if(k==6,s=v;break));
  if(!s,error("cyclic generator missing"));
  my(P=[0],Tr=[0],T=H);
  for(i=0,5,P=elladd(E,P,ellmul(E,T,centerlift(Mod(i,3))));Tr=elladd(E,Tr,T);T=act(T,s));
  if(Tr!=[0] || P==[0],error("unexpected trace or derivative"));
  my(m=minpoly(P[1],x));m=m/content(m);
  print("class field ",M,"; generator order 6; exact trace ",Tr);
  print("primitive x polynomial ",m);
  if(m!=97260426905281600*x^3-166148568145218000*x^2+27955500125903640*x-22661011203303609,error("cubic discrepancy"));
  my(k=hasthird(nf,E,P), line=vector(2,i,hasthird(nf,E,elladd(E,P,ellmul(E,[1,0],i)))));
  print("3-divisible P: ",k,"; P+(1,0), P+2(1,0): ",line);
  if(k || vecsum(line)!=1,error("marked Kummer line"));
  print("PASS")
};
iferr(audit(),e,print(e);quit(1));quit
