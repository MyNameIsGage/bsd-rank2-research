\\ Deterministic exact-sign check of the finite core-path construction.
instance(p,k)={
  my(m=k+2,t=Mod(1,p),A=matrix(m,k,i,j,if(i<=k,i==j,random(p)))*t);
  my(B=matker(A~),beta=vector(m,i,1+random(p-1)),L=2^m,X=vector(L),a0=0,
     edges=0,minors=0,degenerate=0);
  my(F=matrix(m,m+1,i,j,if(j<=k,beta[i]*A[i,j],random(p)))*t);
  my(S=matrix(m,m+1,i,j,if(j<=k,0,if(j==m+1,random(p),B[i,j-k])))*t);
  for(mask=0,L-1,
    my(AK=matrix(m,m+1,i,j,if(bittest(mask,i-1),F[i,j],S[i,j])));
    X[mask+1]=vector(m+1,j,(-1)^(hammingweight(mask)+m+1+j)*
      matdet(vecextract(AK,(1<<m)-1,(1<<(m+1))-1-(1<<(j-1)))))~;
    if(AK*X[mask+1]!=Col(vector(m)),error("cofactor not in the kernel"));
    if(hammingweight(mask)==k,
      my(d=matdet(vecextract(A,mask,(1<<k)-1)),u=d^2*prod(i=1,m,if(bittest(mask,i-1),beta[i],1)));
      if(mask==(1<<k)-1,a0=X[mask+1][m+1]/u;if(!a0,error("zero calibration")));
      if(X[mask+1][m+1]!=a0*u,error("complementary signs"));
      minors++;if(d==0,degenerate++)
    )
  );
  for(mask=0,L-1,for(i=1,m,if(!bittest(mask,i-1),
    if(S[i,]*X[mask+1+(1<<(i-1))]!=F[i,]*X[mask+1],error("edge orientation"));
    edges++)));
  [p,k,minors,degenerate,edges]
};
run()={setrand(1126003);my(v=List());foreach([3,5,7],p,for(k=1,6,listput(v,instance(p,k))));print("cases ",Vec(v));print("PASS")};
iferr(run(),e,print(e);quit(1));quit(0)
