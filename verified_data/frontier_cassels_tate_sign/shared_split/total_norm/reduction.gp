read("../../cyclic_fields/norm.gp");
atw1(c,t)=subst(Polrev(c[2],'z),'z,t)/c[1];
atCommon(c,w,b)=sum(i=0,1,sum(j=0,23,c[2][1+j+24*i]*w^j*b^i))/c[1];
reducedTotal(g,dcoef,rev,c)={
  my(w=Mod('z,Polrev(g,'z)),wr=atw1(rev,w),d=atw1(dcoef,w),s=(d+1)/2,b=Mod('y,'y^2-s*'y+50*d+217),br=s-b);
  if(atw1(rev,wr)!=w||atw1(dcoef,wr)!=d,error("first reversal"));
  my(delta=b-br,ct=atCommon(c,w,b),ctRev=atCommon(c,wr,br));
  if(ctRev!=-ct,error("common target not anti-invariant"));
  my(x0=ct/delta^25,a=w+wr,h=(w-wr)*delta,cols=matrix(48,24));
  for(i=1,24,cols[,i]=coordsInTower(a^((i-1)%12)*h^((i-1)\12),[24,2],['z,'y])~);
  my(piv=Vec(matindexrank(cols)[1]));if(#piv!=24,error("incomplete fixed basis"));
  my(inv=vecextract(cols,piv,[1..24])^-1,co=t->inv*vecextract(coordsInTower(t,[24,2],['z,'y])~,piv));
  my(f=co(a^12),eq=co(h^2),val=co(x0));
  if(f[13..24]!=vector(12)~||eq[13..24]!=vector(12)~,error("bad fixed tower"));
  my(rel=concat(Vec(-f[1..12]),1),h2=packVector(eq[1..12]),v=packVector(val));
  if(subst(Polrev(rel,'x),'x,a)!=0||!polisirreducible(Polrev(rel,'x)),error("trace generator"));
  if(atw1(h2,a)!=h^2,error("radicand"));
  my(back=sum(i=0,1,sum(j=0,11,v[2][1+j+12*i]*a^j*h^i))/v[1]);
  if(back*delta^25!=ct,error("recovered full signed total norm target differs"));[rel,h2,v]
};
positive(E,FX,A,B,C)={
  my(cb=1/prod(i=1,5,atP(FX,ellneg(E,B[i]))),norm=prod(i=1,5,prod(j=1,5,1/(A[i][1]-B[j][1]))));
  if(C*cb!=norm,error("total norm positive control"));1
};
