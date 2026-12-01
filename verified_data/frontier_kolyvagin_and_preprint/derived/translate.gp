E=ellinit([0,1,1,-2,0]);
R=ellsub(E,[0,0],[1,0]);
[A,B]=ellxn(E,5);
curve=v^2+v-u^3-u^2+2*u;
addition=(x+1+u+R[1])*(u-R[1])^2-(v-R[2])^2;
tr=polresultant(subst(pol,x,u),polresultant(curve,addition,v),u);
fac=factor(tr);
print("R=",R," translated orbit factor degrees ",[poldegree(f)|f<-fac[,1]]);
check_orbit(h)=
{
  my(P=polresultant(subst(h,x,y),A-y*B,y),ff=factor(P),f=ff[1,1]);
  print("division factor degrees: ",[poldegree(hh)|hh<-ff[,1]]);
  if(poldegree(f)!=5,return(0));
  print("quintic for x(Q): ",f);
  my(t=Mod(x,f),xx=subst(A,x,t)/subst(B,x,t));
  if(subst(h,x,xx)!=0 || poldegree(minpoly(xx))!=5,error("field mismatch"));
  my(g=subst(f,x,y),v=Mod(y,g),ys=nfroots(g,x^2+x-(v^3+v^2-2*v)),Q,P,verified=0);
  if(#ys!=2,error("missing quintic points"));
  foreach(ys,yy,Q=[v,yy]; P=elladd(E,ellmul(E,Q,5),R);
    if(subst(pol,x,P[1])==0,
        if(!ellisoncurve(E,Q) || !ellisoncurve(E,P),error("points off curve"));
        print("field: ",g,"; x(Q)=y, y(Q)=",lift(yy));
        print("P=[5]Q+R has the required quintic x(P) and both points are on E");
        verified++));
  if(verified!=1,error("expected one signed match"));
  return(1);
}
if(!vecmax([check_orbit(h)|h<-fac[,1]]),error("no quintic division factor"));
