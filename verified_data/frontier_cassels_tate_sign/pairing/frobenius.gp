\\ Identify the order of the Weil pairing in the finite-field Kummer readout.
run()={
  my(p=if(target==2834,4931,6451),z=ffgen([p,5],'z),unit=z^0,D=ellinit(F,p),C=ellinit(F,z));
  my(P1=if(target==2834,[-10,109],[2,26]),tau=elldivpol(D,5),ts=List(),xn=ellxn(F,5));
  foreach(polrootsmod(tau,p),xx,foreach(ellordinate(D,xx),yy,listput(ts,[xx,yy])));
  if(#ts!=24,error("missing rational torsion"));
  for(j=1,2,
    my(P=[P1,P2][j],xs=polrootsmod(xn[1]-P[1]*xn[2],z),S=[0]);
    if(#xs!=25,error("division fiber not split"));
    foreach(ellordinate(C,xs[1]),yy,my(A=[xs[1],yy]);if(ellmul(C,A,5)==P*unit,S=A));
    if(S==[0],error("no oriented lift of point"));
    my(B=ellsub(C,apply(s->s^p,S),S),same=0,reverse=0,nz=0);
    if(B==[0]||ellmul(C,B,5)!=[0]||apply(s->s^p,B)!=B,error("unexpected Frobenius difference"));
    foreach(Vec(ts),A,
      my(A0=lift(A)*unit,m=lift(elltatepairing(D,A,P,5)^((p-1)/5))*unit);
      my(direct=ellweilpairing(C,A0,B,5),back=ellweilpairing(C,B,A0,5));
      if(m^(-2)!=back^2,error("wrong inverse-square character"));if(m==direct,same++);if(m==back,reverse++);if(m!=1,nz++)
    );
    print("[point, prime, rational 5-torsion points, nonidentity, hits e(T,Fr(S)-S), hits e(Fr(S)-S,T)] ",[j,p,#ts,nz,same,reverse]);
    if(same!=24 || reverse!=4 || nz!=20,error("orientation inconclusive"))
  );
  print("PASS")
};
iferr(run(), err, print(err); quit(1));
quit;
