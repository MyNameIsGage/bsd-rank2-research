row(A)={
  my(E=ellinit(A),gr=ellglobalred(E),T=elltors(E)[1],ci=if(E.disc>0,2,1),M,S);
  [M,S]=msfromell(E,1);
  my(c=mseval(M,S,[oo,0]),u=c/ci);
  [gr[1],E.disc,ellrank(E)[1..2],gr[3],T,ci,[numerator(c),denominator(c)],[numerator(u),denominator(u)]];
};
print("curves ",apply(a->row(a),[[0,-1,1,-10,-20],[1,1,1,-10,-10]]));
