\\ Fast, standalone replay using a torsion basis independent of the MW reductions.
\\ The tested coefficient is the square of the Weil logarithm of the two
\\ Frobenius Kummer values. Inverting all Tate pairings preserves this digit.
require(ok,reason)=if(!ok,error(reason));

check(q,r,g,expected_digit) = {
  my(E=ellinit([0,1,1,-2,0],r), P=[[0,0],[1,0]], roots=polrootsmod(elldivpol(E,q),r));
  my(zeta=Mod(g,r)^((r-1)/q), T=[roots[1],ellordinate(E,roots[1])[1]], U,w);
  require(isprime(r) && #roots==(q^2-1)/2 && znorder(Mod(g,r))==r-1,"rational torsion");
  for(j=2,#roots,
    U=[roots[j],ellordinate(E,roots[j])[1]];
    w=ellweilpairing(E,T,U,q);
    if(w!=1,break)
  );
  require(w!=1,"basis");
  U=ellmul(E,U,lift(1/Mod(znlog(w,zeta,q),q)));
  require(ellweilpairing(E,T,U,q)==zeta && ellmul(E,T,q)==[0] && ellmul(E,U,q)==[0],
          "symplectic normalization");
  my(K=matrix(2,2));
  for(i=1,2,
    my(v=elltatepairing(E,U,P[i],q)^((r-1)/q), u=elltatepairing(E,T,P[i],q)^((r-1)/q));
    K[1,i]=(-znlog(v,zeta,q))%q;
    K[2,i]=znlog(u,zeta,q);
  );
  my(k=matdet(K)%q);
  require(k^2%q==expected_digit,"Frobenius Kummer determinant square");
  print("{\"q\":",q,",\"r\":",r,",\"g\":",g,",\"T1\":",lift(T),",\"T2\":",lift(U),
        ",\"kummer_columns\":",[Vec(K[,1]),Vec(K[,2])],",\"weil_log\":",k,
        ",\"square\":",k^2%q,"}");
};

run() = {
  my(rows=[[7,281,3,2],[3,127,3,0],[3,523,2,1],[3,12421,7,1],
           [5,116201,3,1],[7,38711,7,4],[7,1655123,2,1],[7,8171437,2,4],
           [7,12559093,2,2],[7,29827183,28,0],[7,27992819,28,1],[11,2678941,2,1],
           [11,4080847,3,1],[13,6016063,3,10],[13,8089693,2,4]]);
  for(i=1,#rows,check(rows[i][1],rows[i][2],rows[i][3],rows[i][4]));
};
iferr(run(),e,print("ERROR ",e);quit(1));
quit(0)
