E=ellinit([1,-1,0,-672055191,-6705708066275]);
F=ellinit([1,-1,0,234,256]);
G=ellinit([1,0,1,0,2]);
R=[-14967,7490]; P=[[2,26],[-1,5],[29,161]]; U=[[-1,1],[0,1]];
A=[2,1,0;1,0,1;1,0,0];
gram(C,pts,k)={my(s=ellpadics2(C,5,k),z=log(6+O(5^(k+2))));ellpadicheightmatrix(C,5,k,pts)*[1,-s]~/z};
rmod(M,n)=matrix(matsize(M)[1],matsize(M)[2],i,j,lift(M[i,j]+O(5^n)));
sigmaDigit(C,P)={
  my(red=ellglobalred(C),n=ellcard(ellinit(C,5))*lcm(apply(local->local[4],red[5])),Q=ellmul(C,P,n));
  if(n%5==0,error("not a 5-unit multiplier"));
  my(t=-Q[1]/Q[2],den=sqrtint(denominator(Q[1])));
  if(den^2!=denominator(Q[1]) || valuation(t,5)<1 || valuation(t/den,5)!=0,error("formal denominator"));
  my(sigmaUnit=Mod(t/den,25)*(1+C.a1*Mod(t,25)/2),j=Mod(lift(sigmaUnit^4-1)/5,5)/4);
  lift(-2*j/n^2)
};
sigmaGram(C,S)={
  my(diag=apply(P->sigmaDigit(C,P),S));
  matrix(#S,#S,i,j,if(i==j,diag[i],lift(Mod(sigmaDigit(C,elladd(C,S[i],S[j]))-diag[i]-diag[j],5)/2)))
};
probe(k)={
  my(M=gram(F,P,k),H=2*A~*M*A,g=gram(E,[R],k),B=gram(G,U,k),z=log(6+O(5^(k+2))));
  print("PREC ",k);
  print("F gram mod 125 ",rmod(M,3));
  print("F det mod 125 ",lift(matdet(M)+O(5^3)));
  if(valuation(matdet(M)-ellpadicregulator(F,5,k,P)/z^3,5)<3,error("rank-three regulator mismatch"));
  print("E height mod 125 ",rmod(g,3));
  print("marked E gram mod 5 ",rmod(H,1));
  print("det marked E gram mod 5 ",lift(matdet(H)+O(5)));
  print("1058C1 gram mod 125 ",rmod(B,3));
  my(sG=sigmaGram(G,U));
  print("1058C1 sigma control mod 5 ",sG);
  if(sG!=rmod(B,1),error("1058C1 sigma control mismatch"));
  my(curve37=ellinit([0,0,1,-1,0]),mst=ellpadicregulator(curve37,5,k,[[0,0]])/(-2*5),mstPublished=2+4*5+5^2+2*5^3+2*5^4);
  print("37a1 recovered MST h5(P) mod 3125 ",lift(mst+O(5^5))," published ",mstPublished);
  if(valuation(mst-mstPublished,5)<5,error("37a1 height mismatch"));
  print("direct height restriction difference mod 5 ",lift(H[1,1]-g[1,1]+O(5)));
  if(valuation(H[1,1]-g[1,1],5)<1,error("marked rational line mismatch"));
  print("determinant and rational height ",[lift(matdet(H)+O(5)),lift(g[1,1]+O(5))]);
  my(sF=sigmaGram(F,P),sE=sigmaGram(E,[R]));
  print("independent sigma E ",sE," F ",sF);
  if(sF!=rmod(M,1) || sE!=rmod(g,1),error("independent sigma matrix mismatch"));
};
print("PARI ",version());for(i=1,2,probe([8,12][i]));print("PASS");quit;
