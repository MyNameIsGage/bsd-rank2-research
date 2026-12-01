\\ Evaluate z-dependent field elements at a conjugate root of their polynomial.
atRoot(c,r)=subst(lift(c),'z,r);
diffPoint(P,chart,W,scale,E,u,v)={
  my(Pv=apply(a->atRoot(a,v),P),hh=apply(a->atRoot(a,u),chart[5])*Pv);
  if(!hh,error("exceptional conjugate on osculating hyperplane"));
  my(X=apply(a->atRoot(a,u),chart[6])*Pv/hh,Y=apply(a->atRoot(a,u),chart[7])*Pv/hh);
  my(s=atRoot(scale,u),xe=s^2*(X+atRoot(W.b2,u)/12)-E.b2/12);
  my(ye=(s^3*(2*Y+atRoot(W.a1,u)*X+atRoot(W.a3,u))-E.a1*xe-E.a3)/2);
  if(!ellisoncurve(E,[xe,ye]),error("ordered pair off target"));
  [xe,ye];
};
distinctRoot(pol,roots,t)={
  my(ff=subst(pol,'z,t));
  foreach(roots,u,my(q=divrem(ff,t-u));if(q[2],error("remainder removing previous root"));ff=q[1]);
  Mod(t,ff);
};
cocycles()={
  my(E=ellinit(modelE));
  for(i=1,#data,my(Q=forms(data[i]),field=fieldPoint(Q),f=field[2],P=field[3],J=pointedChart(Q,P));
    my(W=ellinit(J[1]),s=mappedResidual(data[i],Q,J,E)[2],u=Mod('z,f));
    my(v=distinctRoot(f,[u],'y),w=distinctRoot(f,[u,v],'x));
    my(T=diffPoint(P,J,W,s,E,u,v),rev=diffPoint(P,J,W,s,E,v,u));
    if(elladd(E,T,rev)!=[0],error("antisymmetry"));
    my(U=diffPoint(P,J,W,s,E,v,w),V=diffPoint(P,J,W,s,E,u,w));
    if(elladd(E,T,U)!=V,error("triple cocycle"));
    print("model ",i+offset," hyperplane ",field[1]," polynomial ",f);
    print("section point P(u) = ",apply(lift,P)~);
    print("D(u,v) x coefficients [u^i v^j] = ",matrix(5,4,a,b,polcoef(lift(polcoef(lift(T[1]),b-1,'y)),a-1,'z)));
    print("D(u,v) y coefficients [u^i v^j] = ",matrix(5,4,a,b,polcoef(lift(polcoef(lift(T[2]),b-1,'y)),a-1,'z)));
    print("antisymmetry and all ordered distinct triples checked"));
};
setrand(seed);iferr(cocycles();print("PASS"),err,print(err);quit(1));quit;
