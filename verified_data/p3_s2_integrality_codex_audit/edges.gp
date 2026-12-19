\\ Extra audits of section 8.4. The second-digit diagnostic depends
\\ on the chosen first pivot and scalar lift. Use the first active point.
edges(rows)={
  my(jfun=u->(u+27)*(u+3)^3/u);
  require(subst(subst(polmodular(3),x,jfun(t)),y,jfun(729/t))==0,"Phi3");
  print("Phi3 identity exact");
  my(ok=0,bad=0,N=0,J=0,D=0);
  foreach(rows,q,
    my(E=ellinit(q[2]),C=ellinit(q[2],3),B=q[3],m=ellcard(C),M=m/3,sp=localtest(E,m));
    my(d=data(E,B,3,m),G=d[1],z=d[2],a=v3(d[3]),k=v3(d[4]),gd=ellglobalred(E));
    canonical(E);
    if(gd[3]%3==0,
      print("excluded ",q[1]," ",[gd[3],a,k]);
      bad+=(a< -2 || k<0);next
    );
    foreach(gd[5],g,M=lcm(M,g[4]));
    require(column(E,B,M,G,z,sp) && ((k>=1)==(a>=-1 || sp)),"edge");
    if(#B!=3,ok++);
    if(sp,
      my(i=1);
      while(v3(B[i][1])<0 || ellmul(C,Mod(B[i],3),M)==[0],i++);
      my(T=ellmul(C,Mod(B[i],3),-M),c=if(slope(C,T)-C.a1==M,2,1));
      my(h=v3(2*c*z[i]-9*G[i,i]));
      N++;J+=((h>=2)==(v3(E.j^2-1)>=3));D+=((h>=2)==(v3(E.disc^2-1)>=3))
    )
  );
  print("[extra columns,excluded violations,split,match j,match disc] ",[ok,bad,N,J,D]);
  require([ok,bad,N,J,D]==[18,6,15,7,11],"edge counts")
}
