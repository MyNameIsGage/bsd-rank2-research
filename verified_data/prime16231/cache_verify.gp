\\ Independent row origin and convolution, using PARI's direct path evaluator
\\ and polynomial ring F_p[X]/(X^p - 1). The caller supplies p before this file.
default(parisizemax,256000000);
verify_rows() = {
  my(E=ellinit([0,1,1,-2,0]), M, S, K, F='x^p-1, B, H, R, HC, binf, a, b);
  [M,S]=msfromell(E,1);
  K=Polrev(vector(p,i,if(i==1,Mod(0,p),1/Mod(i-1,p))));
  for(y=0,389,
    B=vector(p,i,
      a=if(y==389,oo,(i-1)/p);
      b=if(y==389,(i-1)/p,if(y==0,oo,((i-1)*y-1)/(p*y)));
      mseval(M,S,[a,b]));
    binf=mseval(M,S,if(y==389,[oo,0],if(y==0,[0,oo],[0,-p/y])));
    R=Polrev(vector(p,i,B[1+((1-i)%p)]));
    HC=liftall(Vecrev((R*K)%F,p));
    H=vector(p,i,HC[1+((1-i)%p)]);
    print([y,binf,B,H]);
  );
};
iferr(verify_rows(),e,print("ERROR: ",e);quit(2));
quit
