\\ Work integrally on the q-primary part before taking a mixed coefficient.
qrow(A,points,q,l)={
  my(E=ellinit(A),F=ellinit(A,l),w=weight(E,q,l),h=w[2],power=q^valuation(h,q),m=h/power,H=w[4],G=ellmul(F,H,m));
  if(ellorder(F,G)!=power,error("q-primary basis"));
  my(row=apply(P->elllog(F,ellmul(F,P,m),G,power),points));
  [l,power,m,row,w[7]];
};
