res(x,p,n)=lift(x+O(p^n));
matres(M,p,n)=matrix(matsize(M)[1],matsize(M)[2],i,j,res(M[i,j],p,n));
check(k)={
  my(E=ellinit([1,0,1,0,2]),P=[-1,1],Q=[0,1],R=elladd(E,P,Q),U=[1,1;0,1]);
  my(z=log(6+O(5^(k+2))),D=[33,105;105,83],g=ellpadics2(E,5,k));
  my(G=ellpadicheightmatrix(E,5,k,[P,Q])*[1,-g]~/z);
  my(s=Mod(D[1,1],125)/Mod(res(G[1,1],5,3),125),raw=z/5,point=-raw/2);
  print("PARI ",version(),", working precision ",k);
  print("N, Frobenius trace, basis, P+Q ",[ellglobalred(E)[1],ellap(E,5),P,Q,R]);
  print("T Gram ",matres(G,5,3),", theta Gram ",matres(G/2,5,3),", printed Gram ",D);
  print("T Gram after integral shear ",matres(U~*G*U,5,3),", required scalar mod 125 ",lift(s));
  print("determinants [T,theta,printed,MST bilinear,MST polarized point] mod 125 ",
    [res(matdet(G),5,3),res(matdet(G/2),5,3),matdet(D)%125,res(matdet(raw*G),5,3),res(matdet(point*G),5,3)]);
  print("MST scale factors relative to T [bilinear,polarized point] ",[res(raw,5,3),res(point,5,3)]);
  my(theta=6-1/6, translation=5/theta, trial=-z/(2*theta));
  print("finite character value of theta ",theta,", conversion from MST point ",translation);
  print("finite-character candidate scalar mod 125,625,3125 ",[res(trial,5,3),res(trial,5,4),res(trial,5,5)]);
  print("candidate mod 125 on stated and sheared bases ",matres(trial*G,5,3)," ",matres(trial*U~*G*U,5,3));
  print("candidate versus constant 6, sheared basis mod 625 ",matres(trial*U~*G*U,5,4)," ",matres(6*U~*G*U,5,4));
  if(matres(trial*G,5,3)==D || matres(trial*U~*G*U,5,3)!=D || res(trial,5,4)==6,error("finite character hypothesis failed"));
  if(matres(G,5,3)!=[68,12;12,26] || matres(G/2,5,3)==D || matres(lift(s)*U~*G*U,5,3)!=D || lift(s)!=6,error("source comparison failed"));
  if(matdet(D)%125==res(matdet(raw*G),5,3) || matdet(D)%125==res(matdet(point*G),5,3),error("MST determinant rejection failed"));
  if(kronecker(matdet(D),5)!=1 || kronecker(res(matdet(G/2),5,3),5)!=1,error("regularity and square-class check failed"));
};
controls()={
  my(E=ellinit([0,0,1,-1,0]),G=ellinit([0,1,1,-2,0]),B=[[0,0],[1,0]]);
  my(h=-ellpadicregulator(E,5,12,[[0,0]])/(2*5),b=-2*h);
  print("37a1 mod 125 [MST point, MST pairing(P,P), archived point example, archived regulator example] ",[res(h,5,3),res(b,5,3),(-201147061754703)%125,138360994885922%125]);
  if(res(h,5,3)!=(-201147061754703)%125 || res(h,5,3)!=138360994885922%125 || res(b,5,3)==res(h,5,3),error("37a1 example mismatch"));
  my(det=ellpadicregulator(G,7,10,B)/7^2,old=22975764581280320);
  print("389a1 at 7 [MST bilinear determinant, polarized point determinant, archived example] mod 343 ",[res(det,7,3),res(det/4,7,3),old%343]);
  if(res(det/4,7,3)!=old%343 || res(det,7,3)==old%343,error("389a1 example mismatch"));
  my(trial7=-log(8+O(7^8))/(2*(8-1/8)));
  print("corresponding finite-character scalar at 7 mod 343 ",res(trial7,7,3));
};
check(8);check(12);controls();print("PASS");quit;
