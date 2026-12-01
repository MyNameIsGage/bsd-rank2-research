pack(z)={my(c=Vecrev(lift(z)),d=denominator(content(c)));[d,c*d]};

\\ Incoming F has y^2+xy=x^3-607x+5721. Put X=x-u, Y=y+x/2.
twoModel(u)={my(A=3*u+1/4,B=3*u^2+u/2-607);[0,-2*A,0,A^2-4*B,0]};
twoForward(P,u)={
  if(P==[0],return(P));my(X=P[1]-u,Y=P[2]+P[1]/2,A=3*u+1/4,B=3*u^2+u/2-607);
  if(!X,return([0]));[X+A+B/X,Y*(1-B/X^2)];
};
twoDual(P,u)={
  if(P==[0],return(P));my(X=P[1],Y=P[2],A=3*u+1/4,B=3*u^2+u/2-607,C=A^2-4*B);
  if(!X,return([0]));my(xx=(X-2*A+C/X)/4+u);[xx,Y*(1-C/X^2)/8-xx/2];
};

exact(target,modelE,modelF,pts)={
  my(E=ellinit(modelE),F=ellinit(modelF),n=if(target==2834,2,3),u=0,J,v=0,eta,dual,M,marked,scale=if(n==2,3,1));
  my(cubic=4*'y^3+'y^2-2428*'y+22884);
  if(n==2,
    if(!polisirreducible(cubic),error("2-torsion degree"));u=Mod('y,cubic);M=twoModel(u);J=ellinit(M);
    eta=(P->twoForward(P,u));dual=(P->twoDual(P,u)),
    my(iso=ellisomat(F,3,0)[1][2]);J=ellminimalmodel(ellinit(iso[1]),&v);M=J[1..5];
    eta=(P->ellchangepoint(ellisogenyapply(iso[2],P),v));dual=(P->ellisogenyapply(iso[3],ellchangepointinv(P,v))));
  marked=vector(#pts,i,ellmul(J,eta(pts[i]),scale));
  for(i=1,#pts,
    if(!ellisoncurve(J,marked[i]) || dual(eta(pts[i]))!=ellmul(F,pts[i],n),error("rational dual composition"));
    if(ellmul(F,dual(marked[i]),if(n==2,1,2))!=ellmul(F,pts[i],6),error("ordered rational marking")));
  my(p=if(n==2,3,61),ap=[ellap(E,p),ellap(F,p)]);
  if(E.disc%p==0||F.disc%p==0||(ap[1]%p)!=0||(ap[2]%p)==0,error("geometric isogeny exclusion"));
  [if(n==2,Vecrev(cubic),[]),apply(pack,M),apply(P->apply(pack,P),marked),[p,ap],Vec(ellisomat(E,0,1)[2][1,]),Vec(ellisomat(F,0,1)[2][1,])];
};

finite(target,modelE,modelF,pts,p,slot)={
  my(E=ellinit(modelE,p),F=ellinit(modelF,p),n=if(target==2834,2,3),t=if(n==2,1,2),sk=if(n==2,3,1),u=0,J,v=0,eta,dual);
  if(n==2,
    my(roots=polrootsmod(4*'y^3+'y^2-2428*'y+22884,p));if(slot>#roots,return([]));u=roots[slot];J=ellinit(twoModel(u),p);
    eta=(P->twoForward(P,u));dual=(P->twoDual(P,u)),
    my(iso=ellisomat(ellinit(modelF),3,0)[1][2],model=ellminimalmodel(ellinit(iso[1]),&v));J=ellinit(model[1..5],p);
    eta=(P->ellchangepoint(ellisogenyapply(iso[2],P),v));dual=(P->ellisogenyapply(iso[3],ellchangepointinv(P,v))));
  my(oldPhi=P->transportPoint(F,E,P),psi=P->ellmul(E,oldPhi(dual(P)),t));
  my(Z=List());foreach(polrootsmod(elldivpol(F,5),p),xx,foreach(ellordinate(F,xx),yy,listput(Z,[xx,yy])));
  if(#Z!=24,error("not a full 5-torsion split"));my(D=concat([[0]],Vec(Z)),U=apply(eta,D),V=apply(psi,U),BAS=[]);
  if(#Set(U)!=25 || #Set(V)!=25,error("torsion map is not bijective"));
  for(i=1,25,if(!ellisoncurve(J,U[i]) || !ellisoncurve(E,V[i]) || dual(U[i])!=ellmul(F,D[i],n),error("torsion transformation"));
    for(j=1,25,
      if(psi(elladd(J,U[i],U[j]))!=elladd(E,V[i],V[j]),error("new map not additive"));
      if(i==1 || j==1,next);
      my(w=ellweilpairing(J,U[i],U[j],5),z=ellweilpairing(E,V[i],V[j],5));
      if(w*z!=1,error("graph not isotropic"));if(!#BAS && w!=1,BAS=[lift(w),lift(z)])));
  my(active=vector(#pts));
  for(k=1,#pts,my(P=ellmul(J,eta(pts[k]),sk));
    for(i=2,25,my(r=elltatepairing(J,U[i],P,5)^((p-1)/5),s=elltatepairing(F,dual(U[i]),pts[k],5)^((p-1)/5));
      if(r^-1!=s^(2*t),error("transported Kummer character"));if(r!=1,active[k]++)));
  [p,lift(u),BAS,625,576,24*#pts,active];
};
