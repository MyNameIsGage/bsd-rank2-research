\\ Inputs A, q and places are supplied by run.py. Use a deterministic local generator.
weight(E,q,l)={
  my(F=ellinit(E[1..5],l), h=ellcard(F), g=lift(znprimroot(l)), H=[], T=[], ys);
  if((l-1)%q || h%q || sum(i=1,#F.cyc,F.cyc[i]%q==0)!=1,error("not an eligible prime"));
  for(x=0,l-1,ys=vecsort(lift(ellordinate(F,Mod(x,l))));
    for(j=1,#ys,my(P=[Mod(x,l),Mod(ys[j],l)]);
      T=ellmul(F,P,h/q); if(T!=[0],H=P;break(2))));
  if(#H!=2 || ellorder(F,T)!=q,error("local quotient generator failed"));
  my(z=Mod(g,l)^((l-1)/q), t=elltatepairing(F,T,H,q)^((l-1)/q));
  my(b=znlog(t,z,q));
  if(type(b)!="t_INT" || b%q==0,error("degenerate Tate weight"));
  [l,h,g,lift(H),lift(T),lift(t),b];
};
report(A,q,L)={
  my(E=ellinit(A),gr=ellglobalred(E));
  print("geometry ",[E.disc,gr[1],gr[3],elltors(E)[1],if(E.disc>0,2,1),ellap(E,q)]);
  print("weights ",apply(l->weight(E,q,l),L));
};
