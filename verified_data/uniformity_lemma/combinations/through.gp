\\ Enumerate the complete prescribed progression, with no stopping rule on moments or w.
through(q, X) = {
  my(E=ellinit([0,1,1,-2,0]), P=[[0,0],[1,0]], step=2*q^2, tested=0, candidates=0, split=0);
  forprimestep(r=step+1,X,step,
    if(r==389,next);
    tested++;
    my(a=ellap(E,r), n=r+1-a);
    if(n%q^2,next);
    candidates++;
    my(Er=ellinit(E[1..5],r), D=ellgroup(Er));
    check(vecprod(D)==n,"order");
    if(#D!=2 || D[2]%q,next);
    split++;
    my(g=znprimroot(r), K=kummer(Er,q,r,g,P));
    print([r,a,D,lift(g),K])
  );
  print([tested,candidates,split])
};
