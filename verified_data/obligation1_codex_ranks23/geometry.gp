comb(A,X,a,b)=elladd(A,ellmul(A,X[1],a),ellmul(A,X[2],b));
den(X)=sqrtint(denominator(X[1]));
test(N,q,r,g,w2)={
  my(c=if(N==389,[0,1,1,-2,0],[1,0,0,0,1]),E=ellinit(c),A=ellinit(c,r));
  my(X=if(N==389,[[0,0],[1,0]],[[0,1],[-1,1]]),Y=X*Mod(1,r));
  my(z=Mod(g,r)^((r-1)/q),n=ellcard(A),L=List(),K=List(),U);
  if(valuation(r-1,q)!=1,error("depth"));
  for(t=1,70,for(a=0,t,for(b=-t,t,
    if(max(a,abs(b))!=t,next);
    my(T=comb(A,Y,a,b));
    if(T==[0]||ellmul(A,T,q)!=[0],next);
    if(#K && ellweilpairing(A,K[1],T,q)==1,next);
    listput(K,T);listput(L,[a,b]);if(#K==2,break(3)))));
  if(#K!=2,error("relations"));
  U=q*matrix(2,2,i,j,L[j][i]);
  if(matdet(U)<0,U[,2]=-U[,2];K[2]=ellneg(A,K[2]));
  my(B=vector(2,j,comb(E,X,U[1,j],U[2,j])),Z=comb(E,X,2,3));
  my(H=matrix(2,2,i,j,
    my(W=elladd(E,Z,X[i]),d=den(W)*den(elladd(E,Z,B[j])),e=den(Z)*den(elladd(E,W,B[j])));
    if((d*e)%r==0,error("move"));
    znlog((Mod(d,r)/e)^((r-1)/q),z,q)));
  my(T=matrix(2,2,i,j,znlog(elltatepairing(A,K[j],Y[i],q)^((r-1)/q),z,q)));
  my(idx=matdet(U)/n);
  if(denominator(idx)!=1||idx%q==0||(H%q!=T%q && H%q!=(-T)%q)||matdet(H)%q!=(idx*w2)%q,error("height"));
  print("[VERIFIED NUMERICALLY] ",[N,q,r]," U=",U," index/#D=",idx," denominators=",H," Tate=",T," weighted=",w2);
};
test(389,7,281,3,2)
test(389,5,1171,2,1)
test(433,5,10711,3,1)
E=ellinit([1,0,0,0,1]); X=ellmul(E,[0,1],2);
print("[VERIFIED NUMERICALLY] 433a1/5 order of 2P mod 5 and v5(t(10P)) ",[ellorder(ellinit(E[1..5],5),X*Mod(1,5)),valuation(den(ellmul(E,X,5)),5)])
