absolute()={
  my(P=Polrev(field12,'x),red=polredbest(P,1),h=red[2],C=apply(q->subst(Polrev(q[2],'x),'x,h)/q[1],target));
  my(f=Polrev(second,'x),join=polcompositum(red[1],f,3),fl=join[1],H=join[2],A=join[3]);
  if(poldegree(fl)!=60,error("unexpected composite"));
  my(Z=Mod('x,fl),co=sum(i=1,5,A^(i-1)*subst(lift(C[i]),'x,H)));
  if(subst(f,'x,A)!=0 || subst(red[1],'x,H)!=0 || subst(P,'x,subst(lift(h),'x,H))!=0,error("field embedding"));
  my(pk=packVector(vector(60,i,polcoef(lift(co),i-1))));
  if(subst(Polrev(pk[2],'x),'x,Z)/pk[1]!=co,error("target"));
  [Vecrev(red[1]),packVector(vector(12,i,polcoef(lift(h),i-1))),Vecrev(fl),pk,packVector(vector(60,i,polcoef(lift(A),i-1))),packVector(vector(60,i,polcoef(lift(H),i-1)))];
};
