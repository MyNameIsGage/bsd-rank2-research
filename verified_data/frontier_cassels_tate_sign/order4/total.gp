totalTransfer()={
  my(t=certifyAction(),W=t[1],B=t[2],ns=vector(4,i,sum(j=0,1,sum(k=0,23,cn[2][1+k+24*j]*W[i]^k*B[i]^j))/cn[1]));
  if(ns[3]!=-ns[1] || ns[4]!=-ns[2],error("signed cycle reversal"));
  my(u=prod(i=1,4,ns[i]),h=sum(i=1,4,W[i]*B[i]),ds=[24,2],vs=['z,'y],mat=matrix(48,12),q=1);
  for(i=1,12,mat[,i]=coordsInTower(q,ds,vs)~;q*=h);
  my(v=coordsInTower(u,ds,vs)~,ids=Vec(matindexrank(mat)[1]),co=vecextract(mat,ids,[1..12])^-1*vecextract(v,ids));
  if(mat*co!=v,error("degree-12 contraction"));
  my(H=Mod('z,Polrev(hpoly,'z)),a=Mod('x,Polrev(second,'x)*H^0),cv=sum(i=1,5,a^(i-1)*atW(t60[i],H)));
  if(norm(cv)!=subst(Polrev(Vec(co),'z),'z,H),error("failed independent tower norm via degree 60"));
  my(rh=sum(i=1,4,W[1+(i+1)%4]*B[i]),rS=subst(Polrev(Vec(co),'x),'x,rh));
  my(h6=h+rh,M6=matrix(48,6),vp=1);
  for(i=1,6,M6[,i]=coordsInTower(vp,ds,vs)~;vp*=h6);
  my(ri=Vec(matindexrank(M6)[1]));if(#ri!=6,error("degree-six generator"));
  my(inv6=vecextract(M6,ri,[1..6])^-1,desc=v->inv6*vecextract(coordsInTower(v,ds,vs)~,ri));
  my(objects=[vp,u+rS,u*rS,(u-rS)^2],six=apply(desc,objects));
  for(i=1,4,if(M6*six[i]!=coordsInTower(objects[i],ds,vs)~,error("fixed field projection")));
  my(poly6=concat(Vec(-six[1]),1),f25=polcompositum(Polrev(first),Polrev(second),2));
  if(!polisirreducible(Polrev(poly6)) || poldegree(f25)!=25 || !polisirreducible(f25),error("field presentation"));
  [packVector(co),poldegree(minpoly(norm(cv))),[1,3,4,2]*[1,2,4,3]~,poly6,
   apply(packVector,six[2..4]),Vecrev(f25)];
};
