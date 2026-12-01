findbasis(G,D,sgn) = {
  my(N=80,V=List(),W=List(),u);
  for(a=-N,N,for(b=-N,N,u=[a,b]~;
    my(h=lift((u~*G*u)*sgn));
    if(h==D[1,1],listput(V,u));
    if(h==D[2,2],listput(W,u))));
  my(best=[],height=2*N);
  for(i=1,#V,for(j=1,#W,my(U=Mat([V[i],W[j]]));
    if(abs(matdet(U))==12 && vecmax(abs(Vec(concat(Vec(U[,1]),Vec(U[,2])))))<height && lift(sgn*V[i]~*G*W[j])==D[1,2],
       best=U;height=vecmax(abs(Vec(concat(Vec(U[,1]),Vec(U[,2]))))))));
  if(best==[],error("no index-12 witness in search box"));
  if(lift(sgn*best~*G*best)!=D,error("failed signed matrix check"));
  print("sign, matrix, integral determinant ",[sgn,best,matdet(best)])
};
run()={
  my(E=ellinit([0,1,1,-2,0]),B=[[0,0],[1,0]],p=23,M=ellpadicregulator(E,p,22,B)/(2*p)^2);
  my(digits=15,logged=19441060296368577302109213479276326050964);
  print("PARI ",version());
  print("Oct 2004 transcript at p=23: recorded, point-polarized determinant, alternate determinant, mod 23^",digits," ",[logged%p^digits,lift(M+O(p^digits)),lift(4*M+O(p^digits))]);
  if(valuation(M-logged,p)<digits || valuation(4*M-logged,p)>=digits,error("MIT log comparison failed"));
  my(F=ellinit([1,0,1,0,2]),V=[[-1,1],[0,1]],z=log(6+O(5^11)),s=ellpadics2(F,5,10));
  my(H=ellpadicheightmatrix(F,5,10,V)*[1,-s]~/(2*z),G=matrix(2,2,i,j,Mod(lift(H[i,j]+O(5^3)),125)));
  my(D=[33,105;105,83],rr=select(k->Mod(k^2,125)*matdet(G)==Mod(matdet(D),125),[0..124]));
  print("det(A) candidates modulo 125 for either overall sign ",rr);
  if(rr!=[12,113],error("unexpected determinant condition"));
  forstep(sign=-1,1,2,findbasis(G,D,sign));
};
iferr(run(),err,print(err);quit(1));print("PASS");quit;
