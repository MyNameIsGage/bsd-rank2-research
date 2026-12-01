\\ Field elements are exported in the ordered basis a^i b^j, i=0..4, j=0..3.
fieldCoeffs(u)={
  my(co=vector(20,k,polcoef(lift(polcoef(lift(u),(k-1)%5,'y)),(k-1)\5,'z)));
  my(den=denominator(content(co)));[den,co*den];
};

markedCocycle(row,pointNumerators,pointDen,quintic,quartic,autco,autden)={
  my(Q=forms(row),alpha=Mod('z,Polrev(quintic,'z)));
  my(P=apply(c->subst(Polrev(c,'z),'z,alpha)/pointDen,pointNumerators)~);
  my(E=ellinit([1,-1,1,-8109,-279017]),chart=pointedChart(Q,P));
  if(!#chart,error("chosen quintic point is a flex"));
  my(u0=mappedResidual(row,Q,chart,E)[2]);
  my(b=Mod('z,Polrev(quartic,'z)),a=Mod('y,Polrev(quintic,'y)*b^0));
  my(s=sum(j=0,3,sum(i=0,4,autco[1+i+5*j]*a^i*b^j))/autden);
  my(emb=t->subst(lift(t),'z,a),aut=t->subst(lift(t),'y,s));
  my(u=emb(u0),W=ellinit(apply(emb,chart[1])),rows=apply(rr->apply(emb,rr),chart[5..7]));
  my(P0=apply(emb,P),R=P0,Ts=vector(5),orbit=vector(5),target,partial=[0]);
  for(k=1,5,
    R=apply(aut,R);
    if(k<5,
      if(!isOn(Q,R) || rows[1]*R==0,error("conjugate outside generic chart"));
      my(xw=(rows[2]*R)/(rows[1]*R),yw=(rows[3]*R)/(rows[1]*R));
      my(xx=u^2*(xw+W.b2/12)-E.b2/12,yy=(u^3*(2*yw+W.a1*xw+W.a3)-E.a1*xx-E.a3)/2);
      target=[xx,yy];if(!ellisoncurve(E,target),error("translated conjugate off marked Jacobian")),
      if(R!=P0,error("point orbit failed to close"));target=[0]);
    Ts[k]=if(k==1,target,apply(aut,Ts[k-1]));
    partial=elladd(E,partial,Ts[k]);
    if(partial!=target,error("independent conjugate difference mismatch at ",k));
    orbit[k]=[1,Ts[k][1],Ts[k][2],Ts[k][1]^2,Ts[k][1]*Ts[k][2]]);
  if(#Set(Ts)!=5 || partial!=[0] || ellmul(E,Ts[1],5)==[0],error("unexpected cocycle orbit or torsion"));
  my(H=matrix(5,5,i,j,orbit[i][j]),ker=matker(H));
  if(matsize(ker)[2]!=1 || !ker[5,1],error("Miller kernel"));
  my(v=ker[,1]/ker[5,1]);
  if(H*v!=vector(5)~ || apply(aut,v)!=v,error("Miller divisor or field of definition"));
  my(cv=apply(fieldCoeffs,Vec(v)));
  for(k=1,5,for(i=1,20,if((i-1)%5 && cv[k][2][i]!=0,error("Miller coefficient outside quartic"))));
  [apply(fieldCoeffs,Ts[1]),vector(5,i,[cv[i][1],vector(4,j,cv[i][2][5*j-4])])];
};

pairDifference(r,s,ch,u0,nums,den,E)={
  my(emb=t->subst(lift(t),'z,r),u=emb(u0),W=ellinit(apply(emb,ch[1])),H=apply(rr->apply(emb,rr),ch[5..7]));
  my(S=apply(c->subst(Polrev(c,'z),'z,s)/den,nums)~);
  my(X=(H[2]*S)/(H[1]*S),Y=(H[3]*S)/(H[1]*S),xx=u^2*(X+W.b2/12)-E.b2/12);
  [xx,(u^3*(2*Y+W.a1*X+W.a3)-E.a1*xx-E.a3)/2];
};

firstChord(row,nums,den,f)={
  my(Q=forms(row),E=ellinit([1,-1,1,-8109,-279017]),a=Mod('z,Polrev(f,'z)));
  my(poly=divrem(Polrev(f,'y)*a^0,'y-a,'y));if(poly[2]!=0,error("missing root"));
  my(v=Mod('y,poly[1]),points=r->apply(c->subst(Polrev(c,'z),'z,r)/den,nums)~);
  my(P=points(a),ch=pointedChart(Q,P),u0=mappedResidual(row,Q,ch,E)[2]);
  my(A=pairDifference(a,v,ch,u0,nums,den,E),B=pairDifference(v,a,ch,u0,nums,den,E));
  if(!ellisoncurve(E,A) || B!=ellneg(E,A) || ellmul(E,A,5)==[0],error("ordered first chord test"));
  vector(2,k,my(c=vector(20,i,polcoef(lift(polcoef(lift(A[k]),(i-1)\5,'y)),(i-1)%5,'z)));my(d=denominator(content(c)));[d,d*c]);
};
