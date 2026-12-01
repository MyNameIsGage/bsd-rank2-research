\\ Check the complete determinant under sign reversal in the marked pencil.
run()={
  my(H,A,b,t,r,J,Z,variables=['y,'z,'w],Mplus,Mminus);
  if(target==2834,H=2*[1,4;4,0];A=[1,4;2,1];b=2*[3,4];t=1;r=0,
    H=[1,2,0;2,0,4;0,4,0];A=[1,1,3;1,2,1;4,2,2];b=2*[2,1,3];t=2;r=1);
  my(k=r+2);
  J=matrix(k,k);J[r+1,r+2]=1;J[r+2,r+1]=-1;
  Z='x*H+sum(i=1,k,variables[i]*b[i]*A[i,]~*A[i,]);
  Mplus=5*t*J+Z;Mminus=-5*t*J+Z;
  if(Mplus~!=Mminus || matdet(Mplus)!=matdet(Mminus),error("transpose changes an observable"));
  my(co=matdet(Mplus)); for(i=1,k,co=polcoef(co,1,variables[i]));
  my(weighted=matdet(A)^2*prod(i=1,k,b[i])%5);
  if(co%5!=weighted,error("tame coefficient"));
  print("target ",target," PARI ",version());
  print("same formal determinant at both signs ",matdet(Mplus)==matdet(Mminus));
  print("marked quotient [numerators, squares, full-period witness determinant] ",[[t,5-t],[t^2%5,(5-t)^2%5],weighted]);
  print("PASS")
};
iferr(run(), err, print(err); quit(1));
quit;
