\\ gp -fq verified_data/mt_converse_audit/local_arithmetic.gp
\\ All coordinates and heights are calculated before comparison with the pinned data.
\\ The first three entries in each row specify only q, r and the chosen generator.
require(ok, why) = if(!ok,error(why));

\\ Adapt the direct division-point method from ../adjoint_test/verify_division.gp.
\\ Because E[q] is rational, the Frobenius difference is independent of the lift.
frobenius_translation(E, R, q, r) = {
  my(xmap=ellxn(E,q,'x), f=factor(xmap[1]-R[1]*xmap[2])[1,1]);
  my(deg=poldegree(f), x, ER);
  if(deg==1,
    x=-polcoef(f,0)/polcoef(f,1); ER=E,
    require(deg==q,"unexpected Frobenius orbit size");
    x=ffgen(f,'a); ER=ellinit([0,1,1,-2,0],x)
  );
  my(lifts=select(H->ellmul(ER,H,q)==R, apply(y->[x,y],ellordinate(ER,x))));
  require(#lifts==1,"division-point equation");
  my(H=lifts[1], V=ellsub(ER,apply(c->c^r,H),H));
  if(#V==1,return([0]));
  require(deg==q && ellmul(ER,V,q)==[0],"translation order");
  require(poldegree(V[1].pol)<=0 && poldegree(V[2].pol)<=0,"translation field");
  apply(c->Mod(lift(polcoef(c.pol,0)),r),V)
};

weil_log(E, U, V, q, zeta) = {
  if(#U==1 || #V==1,return(0));
  my(w=ellweilpairing(E,U,V,q));
  for(i=0,q-1,if(zeta^i==w,return(i)));
  error("Weil value outside the prescribed roots of unity")
};

row(q,r,g) = {
  require(isprime(q) && isprime(r) && r!=389 && r!=q,"bad input");
  my(E=ellinit([0,1,1,-2,0],r), points=[[0,0],[1,0]], G=ellgroup(E), n=ellcard(E));
  require(E.disc!=0 && #G==2 && G[2]%q==0 && vecprod(G)==n,"full rational q-torsion");
  require(znorder(Mod(g,r))==r-1,"ray generator");
  my(zeta=Mod(g,r)^((r-1)/q), u=apply(R->frobenius_translation(E,R,q,r),points));
  my(w=weil_log(E,u[1],u[2],q,zeta), multiple, T, H, weight, disc);
  if(valuation(n,q)==2,
    multiple=[n/q,n/q],
    \\ For the nonregular row use the orders of the rational reductions,
    \\ clearing the full prime-to-q part as in the reported sublattice.
    my(d=n/q^valuation(n,q));
    multiple=apply(R->d*ellorder(E,ellmul(E,R,d)),points)
  );
  require(vecmin(multiple)>0 && multiple[1]%q==0 && multiple[2]%q==0,"multipliers");
  T=vector(2,j,ellmul(E,points[j],multiple[j]/q));
  require(ellmul(E,T[1],q)==[0] && ellmul(E,T[2],q)==[0],"height columns");
  H=matrix(2,2,i,j,weil_log(E,u[i],T[j],q,zeta));
  weight=n/vecprod(multiple);
  require(valuation(weight,q)==0,"integral unit lattice weight expected on these rows");
  disc=lift(Mod(matdet(H)*weight,q));
  require(disc==w^2%q,"weighted height versus Frobenius square");
  print("{\"q\":",q,",\"r\":",r,",\"g\":",g,",\"eligible\":",if((r-1)%q^2==0,"true","false"),
        ",\"group\":",G,",\"a_r\":",r+1-n,",\"uP\":",lift(u[1]),",\"uQ\":",lift(u[2]),
        ",\"weil_log\":",w,",\"multiples\":",multiple,",\"weight\":\"",weight,
        "\",\"height_matrix\":",[Vec(H[1,]),Vec(H[2,])],",\"disc\":",disc,
        ",\"q_splits_in_F\":",if(Mod(q,r)^((r-1)/q)==1,"true","false"),
        ",\"389_splits_in_F\":",if(Mod(389,r)^((r-1)/q)==1,"true","false"),"}")
};

run() = {
  my(rows=[[7,281,3],[3,127,3],[3,523,2],[3,12421,7],[5,116201,3],
           [5,2715851,2],[7,38711,7],[7,1655123,2],[7,8171437,2],
           [7,12559093,2],[7,29827183,28],[7,27992819,28],
           [11,2678941,2],[11,4080847,3],[13,6016063,3],[13,8089693,2],
           [5,6104201,3]]);
  for(i=1,#rows,row(rows[i][1],rows[i][2],rows[i][3]))
};
iferr(run(),err,print("ERROR ",err);quit(1));
quit(0)
