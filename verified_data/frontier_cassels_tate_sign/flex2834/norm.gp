read("geometry.gp");read("payload.gp");
evaluateAt(a0,f,h,section,curve)={
  my(g=subst(subst(curve,'z,a0),'y,'w),d=Mod('w,g),eq=plane(a0,'x,d),cc=gcd(eq[1],eq[2]));
  if(poldegree(cc)!=1,error("nonseparating field coordinate"));
  my(c=-polcoef(cc,0,'x)/polcoef(cc,1,'x),P=[1,a0,bFrom(a0,c,d),c,d]);
  if(minors(P[2],P[3],P[4],P[5])!=[0,0,0,0,0],error("not on the curve"));
  my(Z=sum(i=1,#section,section[i][2]*prod(j=1,4,P[j+1]^section[i][1][j])));
  if(Z==0,error("chosen fibre contains a flex"));
  my(hval=sum(i=1,5,P[i]*lift(h[i])),c0=norm(Mod(hval,f))/Z^5);
  if(type(lift(c0))!="t_POL"&&type(lift(c0))!="t_FRAC"&&type(lift(c0))!="t_INT",error("wrong norm base"));
  if(poldegree(lift(c0),'w)>0,error("constant fails to be rational"));
  polcoef(lift(c0),0,'w)
};
run()={
  my(v=payload(),curve=eliminant('z),raw=readstr("quintic_section.txt"),section=apply(eval,raw[3..#raw-1]));
  my(c=evaluateAt(0,v[1],v[3],section,curve),d=evaluateAt(1,v[1],v[3],section,curve));
  if(!c||c!=d,error("quintic norm discrepancy"));
  print("Norm(h_X)/Z^5 = ",c);
  print("factorisation of rational normalization ",factor(c));
  print("agreement on two independent degree-five fibres a=0,1");
  print("PASS")
};
iferr(run(),err,print(err);quit(1));
quit;
