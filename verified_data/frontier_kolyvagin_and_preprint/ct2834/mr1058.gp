\\ Direct formal-parameter calculation for MR Example 9.1.3.
sigH(E,m,c,glog,X)={my(U=ellmul(E,X,m),d=sqrtint(denominator(U[1])),t=-U[1]/U[2]);
    if(d^2!=denominator(U[1])||valuation(t,5)<1,error("invalid formal point"));
    2*log((d/t)/(sum(i=1,4,c[i]*t^(i-1))+O(5^4)))/m^2/glog
};
res(M)=matrix(2,2,i,j,lift(M[i,j]+O(5^3)));
check()={
  my(E=ellinit([1,0,1,0,2]),P=[-1,1],Q=[0,1],R=elladd(E,P,Q));
  my(s=ellpadics2(E,5,9),f=ellformallog(E,6,'z));
  my(C=(E.b2/12-s)/2,S=truncate(f+C*f^3),c=vector(4,i,polcoef(S,i)));
  my(m=lcm(ellcard(ellinit(E,5)),ellglobalred(E)[3]),H=matrix(2,2),glog=log(6+O(5^8)));
  H[1,1]=sigH(E,m,c,glog,P);H[2,2]=sigH(E,m,c,glog,Q);
  H[1,2]=(sigH(E,m,c,glog,R)-H[1,1]-H[2,2])/2;H[2,1]=H[1,2];
  my(A=[1,1;0,1],display=[33,105;105,83]);
  print("basis ",[P,Q,R]," multiplier ",m);
  print("sigma/t through t^3, coefficients mod 625 ",vector(4,i,lift(c[i]+O(5^4))));
  print("Gram in gamma-1 coordinates mod 125 ",res(H));
  print("Gram in gamma-gamma^-1 coordinates mod 125 ",res(H/2));
  print("printed matrix ",display);
  print("6 times Gram in P,P+Q basis ",res(6*A~*H*A));
  print("determinants mod 125 in theta and in print ",[lift(matdet(H/2)+O(5^3)),matdet(display)%125]);
  if(res(6*A~*H*A)!=display,error("three-digit reconciliation failed"));
};
check();
quit;
