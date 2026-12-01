jetAt(a0,c0,d0,n)={
  my(t='x+O('x^(n+1)),a=a0+t,c=c0,d=d0);
  my(J=matrix(2,2,i,j,polcoef(plane(a0,c0+if(j==1,'x,0),d0+if(j==2,'x,0))[i],1,'x)));
  if(matdet(J)==0,error("ramification in the chart"));
  my(inv=J^-1);
  for(i=1,n,
    my(vals=plane(a,c,d),correction=inv*apply(v->polcoef(v,i,'x),vals)~);
    c-=correction[1]*t^i;d-=correction[2]*t^i
  );
  my(b=bFrom(a,c,d));
  my(func=[1,a,b,c,d]);
  matrix(n+1,5,i,j,polcoef(func[j],i-1,'x))
};
fibreValue(a0,curve,branch)={
  my(F0=subst(curve,'z,a0),d0=Mod('y,F0));
  my(p=plane(a0,'x,d0),cEq=gcd(p[1],p[2]));
  if(poldegree(cEq)!=1,error("not a separating coordinate"));
  my(c0=-polcoef(cEq,0,'x)/polcoef(cEq,1,'x));
  if(plane(a0,c0,d0)!=[0,0],error("point"));
  my(W=matdet(jetAt(a0,c0,d0,4)));
  norm(W)*subst(branch,'z,a0)^10
};
branchOf(curve)={
  my(disc=factor(poldisc(curve,'y)));
  prod(j=1,matsize(disc)[1],if(disc[j,2]%2,disc[j,1],1))
};
