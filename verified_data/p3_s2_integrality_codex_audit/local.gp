\\ Formal checks. Work directly in t with an exact integer lift of s.
require(b,msg)=if(!b,error(msg))
v3(x)=valuation(x,3)
canonical(E)={
  my(s=ellpadics2(E,3,52));
  require(padicprec(s,3)>=50 && v3(s)>=0 && v3(E.b2*s-E.b4)>=1,"unit root");
  lift(s)
}
ratio(E,s,n)={
  my(X=ellformalpoint(E,n+6,t)[1], a=deriv(ellformallog(E,n+6,t)));
  my(q=-intformal((X+s)*a)-E.a1/2);
  my(b=exp(intformal(q*a-1/t)));
  require(serprec(b,t)>n,"short series");
  truncate(b+O(t^(n+1)))
}
symbolic()={
  my(t=varhigher("T"),E=ellinit([a,b,c,d,e]), X=ellformalpoint(E,12,t)[1], f=deriv(ellformallog(E,12,t)));
  my(S=t+a/2*t^2+(3*a^2/8+b/2-s/2)*t^3+(5*a^3/16+3*a*(b-s)/4+c/2)*t^4);
  S+=(35*a^4/128+(15*b/16-43*s/48)*a^2+29*a*c/24+3*b^2/8-7*b*s/12+5*d/12+s^2/8)*t^5;
  my(res=deriv(deriv(S)/S/f)/f+X+s);
  require(serprec(res,t)>2 && valuation(res,t)>=3,"ODE residual");
  print("symbolic residual zero through t^2")
}
slope(E,P)=(3*P[1]^2+2*E.a2*P[1]+E.a4-E.a1*P[2])/(2*P[2]+E.a1*P[1]+E.a3)
models()={
  my(g=0,h=0,k=0);
  for(i=0,242,
    my(A=vector(5,j,(i\3^(j-1))%3),E=ellinit(A));
    if(!#E || E.disc%3==0 || E.b2%3==0,next);
    my(C=ellinit(A,3),s=canonical(E),b=ratio(E,s,22));
    require((4-ellcard(C)-E.b2)%3==0 && v3(b)>=0 && subst(b,t,0)==1,"canonical series");
    for(j=1,2,require(v3(polcoef(ratio(E,s+j,5),4))==-1,"shift pole"));
    g++;
    if(E.b2%3==1,
      h++;
      for(x=0,2,foreach(ellordinate(C,Mod(x,3)),y,
        my(P=[Mod(x,3),y]);
        if(ellmul(C,P,3)==[0],require((slope(C,P)-C.a1)^2==1,"flex");k++)
      ))
    )
  );
  require([g,h,k]==[108,54,108],"models");
  print("ordinary,anomalous,flex ",[g,h,k]," ratio through t^22, both shifts")
}
\\ For the unique order-3 abscissa r modulo 3, smooth-lift y modulo 9.
\\ In completed-square coordinates Y^2=4x^3+b2 x^2+2 b4 x+b6,
\\ x(2P)-r = (6r^2+b2*r+b4)^2/(4Y^2) - b2/4 - 3r.
localtest(E,m)={
  my(r=(-E.b8*E.b2)%3, Y2=4*r^3+E.b2*r^2+2*E.b4*r+E.b6);
  require(Y2%3==1 && (m==3 || m==6),"flex lift");
  my(err=(6*r^2+E.b2*r+E.b4)^2-(E.b2+12*r)*Y2, sp=(err%9==0));
  my(F=ellchangecurve(E,[1,r,0,0]),u=if(m==3,1,-1));
  require((F.b8+E.disc-u)%9==0 && (E.disc-u)%3==0 && (E.c4^3-1)%9==0,"signed obstruction");
  require(sp==((E.disc-u)%9==0) && sp==(v3(E.j-u)>=2) && sp==(F.b8%9==0),"split");
  sp
}
sample(kind,rows=[])={
  my(ns=0,ms=0,sp=0,n=if(kind==1,2000,if(kind==2,9^5,#rows)));
  if(kind==1,setrand(20261215));
  for(i=1,n,
    my(A=if(kind==1,vector(5,j,random(81)),if(kind==2,vector(5,j,((i-1)\9^(j-1))%9),rows[i][1])),E=ellinit(A));
    if(!#E || E.disc%3==0 || E.b2%3!=1,if(kind==1,i--);next);
    my(m=ellcard(ellinit(A,3)),ok=localtest(E,m));
    if(kind==3,require(m==rows[i][2] && ok==rows[i][3],"census"); canonical(E));
    ns++;ms+=(m==3);sp+=ok
  );
  print("family ",kind," [total,m3,m6,split] ",[ns,ms,ns-ms,sp]);
  require([ns,ms,sp]==[[2000,1003,660],[13122,6561,4374],[913,159,313]][kind],"sample counts")
}
