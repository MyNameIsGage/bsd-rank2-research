run()={
  my(F=ellinit([1,0,0,-607,5721]),P=[-10,109],psi=elldivpol(F,5,'w),t=Mod('w,psi),m2=ellxn(F,2,'w));
  my(t2=subst(m2[1],'w,t)/subst(m2[2],'w,t),u=t+t2,v=t*t2,pu=minpoly(u,'z));
  if(poldegree(pu)!=6||!polisirreducible(pu),error("subgroup field"));
  my(cols=matrix(12,6,i,j,polcoef(lift(u^(j-1)),i-1,'w)),rhs=vector(12,i,polcoef(lift(v),i-1,'w))~);
  my(vco=matinverseimage(cols,rhs));if(cols*vco!=rhs,error("kernel field coordinates"));
  my(U=Mod('z,pu),V=sum(j=1,6,vco[j]*U^(j-1)),ker='x^2-U*'x+V);
  if(t^2-u*t+v||t2^2-u*t2+v,error("kernel"));
  my(iso=ellisogeny(F,ker,0,'x,'y),mapx=iso[2][1],m=iso[2][3],m5=ellxn(F,5,'x),fiber=m5[1]-P[1]*m5[2]);
  my(res=polresultant(fiber,mapx-'y*m^2,'x));res/=pollead(res,'y);
  my(h=res/gcd(res,deriv(res,'y)));h/=pollead(h,'y);
  if(poldegree(h,'y)!=5||h^5!=res,error("fivefold fibres"));
  my(x0=Mod('x,fiber),y0=subst(mapx,'x,x0)/subst(m,'x,x0)^2);
  if(subst(h,'y,y0)!=0,error("generic specialization"));
  print("subgroup generator U=x(T)+x(2T), polynomial ",pu);
  print("V=x(T)x(2T) = ",lift(V));
  print("kernel polynomial x^2-U*x+V; quotient x map numerator coefficients ascending ",vector(6,i,lift(polcoef(mapx,i-1,'x))));
  print("denominator square root coefficients ascending ",vector(3,i,lift(polcoef(m,i-1,'x))));
  print("line polynomial (ascending coefficients) ",vector(6,i,lift(polcoef(h,i-1,'y))));
  print("degree-25 resultant equals the fifth power of the separable degree-five line polynomial after making both monic");
  print("PASS")
};
run();
quit;
