\\ Actual transverse evaluation at the new prime on a reference scaled to P-Q.
E=ellinit([0,1,1,-2,0]);
emit()={
  my(R=ellsub(E,[0,0],[1,0]));
  if(R!=[-1,-2],error("reference model"));
  forprime(l=3,10000,
    if(l==19 || l%5!=4 || kronecker(-7,l)!=-1 || l==389,next);
    my(a=ellap(E,l)); if(a%5,next);
    my(C=ellinit(E[1..5],l),A=ellmul(C,R,-(l+1-a)/5));
    if(ellmul(C,A,5)!=[0],error("not fifth torsion"));
    print(l," ",lift(A))
  )
};
iferr(emit(),e,print(e);quit(1));
quit(0);
