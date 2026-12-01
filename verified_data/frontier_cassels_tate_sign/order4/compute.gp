firstSteps(fc)={
  my(vs=[varlower("r0")]);for(i=1,3,vs=concat(vs,varhigher(Str("r",i),vs[i])));
  my(R=towerRoots(fc,vs),ds=[5,4,3,2],W=vector(4,j,sum(i=0,4,R[1+i]*R[1+(i+3^(j-1))%5]^2)),B=matrix(120,24),v=1);
  for(i=1,24,B[,i]=coordsInTower(v,ds,vs)~;v*=W[1]);
  my(ids=Vec(matindexrank(B)[1]),Bi=vecextract(B,ids,[1..24])^-1);
  vector(4,i,my(V=coordsInTower(W[i],ds,vs)~,co=Bi*vecextract(V,ids));if(B*co!=V,error("first field"));packVector(co));
};
certifyAction()={
  my(w=Mod('z,Polrev(f24,'z)),d=atW(sqrtD,w),W=apply(row->atW(row,w),steps));
  for(i=1,4,if(atW(steps[2],W[i])!=W[i%4+1] || atW(sqrtD,W[i])!=(-1)^(i-1)*d,error("orientation")));
  my(b=Mod('y,'y^2-(d+1)*'y/2+50*d+217),a=Mod('x,Polrev(second,'x)*b^0),s=atAB(sigmaA,a,b),s2=atAB(sigmaA,s,b));
  my(autos=nfgaloisconj(Polrev(quartic,'y)),b1=0);
  foreach(autos,p,my(t=subst(p,'y,b));if(atAB(sigmaA,a,t)==s2,b1=p));
  if(!b1,error("missing stabilizer element"));
  my(B=vector(4),v=b);for(i=1,4,B[i]=v;v=subst(b1,'y,v));
  if(v!=b || #Set(B)!=4,error("second order four"));
  for(i=1,4,if(B[i]^2-(atW(sqrtD,W[i])+1)*B[i]/2+50*atW(sqrtD,W[i])+217,error("quadratic compatibility")));
  [W,B,a];
};
build()={
  my(data=certifyAction(),W=data[1],B=data[2],a=data[3],w=W[1],b=B[1],vs=['z,'y],ds=[24,2]);
  my(E=ellinit([1,-1,1,-8109,-279017]),co=vector(4),num=[1,3,4,2],inv=[1,2,4,3]);
  my(cstar=1,theta=sum(i=1,4,W[i]*B[i]),sumcoef=0);
  for(i=1,4,my(T=apply(row->atAB(row,a,B[i]),Tco),F=apply(row->atW(row,W[i]),Fco));
    if(!ellisoncurve(E,T),error("second conjugate"));
    co[i]=1/(F*[1,T[1],T[2],T[1]^2,T[1]*T[2]]~);
    if(co[i]!=atWBA(scalar,W[i],B[i],a),error("conjugate scalar"));
    cstar*=co[i];sumcoef+=num[i]*inv[i]);
  if(sumcoef!=29 || sumcoef%5!=4,error("signed class transfer"));
  my(C=matrix(48,12),vp=1);for(i=1,12,C[,i]=coordsInTower(vp,ds,vs)~;vp*=theta);
  my(ids=Vec(matindexrank(C)[1]));if(#ids!=12,error("degree-12 generator"));
  my(Ci=vecextract(C,ids,[1..12])^-1,getco=x->Ci*vecextract(x,ids));
  my(cv=coordsInTower(vp,ds,vs)~,eq=getco(cv));if(C*eq!=cv,error("fixed polynomial"));
  my(P=Polrev(concat(Vec(-eq),1),'z));if(!polisirreducible(P),error("degree-12 irreducibility"));
  my(tco=vector(5,i,my(v=coordsInTower(polcoef(lift(cstar),i-1,'x),ds,vs)~,q=getco(v));if(C*q!=v,error("scalar descent"));packVector(q)));
  my(back=sum(i=1,5,a^(i-1)*atW(tco[i],theta)));
  if(back!=cstar,error("scalar reconstruction"));
  [Vecrev(P),packVector(coordsInTower(theta,ds,vs)),tco,num,inv,sumcoef];
};
