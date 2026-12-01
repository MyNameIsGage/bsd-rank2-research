\\ The local coordinate is defined up to sign. Two opposite generators calibrate its square.
measure()={
  my(A=[1,-1,0,94,9],ls=[13,19,31,37,43,103,109,157,163,271,307,313],rows=List());
  foreach(ls,l,
    my(E=ellinit(A,l),card=ellcard(E),grp=ellgroup(E),H=ellgenerators(E)[1]);
    my(g=lift(znprimroot(l)),z=Mod(g,l)^((l-1)/3),w=List());
    if(card%3 || (#grp>1 && grp[2]%3==0),error("unexpected local rank"));
    foreach([H,ellneg(E,H)],V,
      my(T=ellmul(E,V,card/3),t=elltatepairing(E,T,V,3)^((l-1)/3));
      if(T==[0] || ellmul(E,T,3)!=[0] || t==1,error("degenerate weight"));
      listput(w,znlog(t,z,3))
    );
    if(w[1]!=w[2],error("coordinate dependence"));
    listput(rows,[l,card,g,w[1],lift(z),lift(z^w[1])])
  );
  print(Vec(rows))
};
iferr(measure(),e,print(e);quit(1));quit(0)
