\\ Local heights in the two embeddings. Rational power series in z=log_E(t).
localpair(X)={
  my(Y=ellmul(E,X,m),a=Y[1],D=idealnumden(K,a)[2]);
  my(gen=nfbasistoalg(K,bnfisprincipal(K,D,3)[2]),v=vector(2));
  if(idealhnf(K,gen)!=D,error("denominator"));
  for(i=1,2,
    my(rt=(-1)^i*sq,tt=subst(lift(-a/Y[2]),y,rt),g=subst(lift(gen),y,rt));
    if(valuation(tt,p)<1,error("outside formal group"));
    my(zz=subst(form,t,tt),corr=subst(logcorr,z,zz)-s*zz^2/2);
    v[i]=(log(g)-2*(log(zz)+corr))/m^2
  );
  [(v[1]+v[2])/2,(v[1]-v[2])/2]
}
heights(d,pr,n)={
  local(p=pr);
  local(E=ellinit([0,1,1,-4,2]),T=ellminimalmodel(elltwist(E,-d)),K=bnfinit(y^2+d),sq=sqrt(-d+O(p^(n+10))));
  local(m=p+1-ellap(E,p),Q=[[1,0],[0,1]],R=ellrank(T)[4][1],w=Mod(y,y^2+d));
  local(X=[(R[1]+T.b2/12)/(-d)-E.b2/12,(R[2]+1/2)/(-d*w)-1/2]);
  if(!ellisoncurve(E,X) || K.no!=1,error("embedding"));
  local(L=3*n+12,s=ellpadics2(E,p,n+4),form=Pol(ellformallog(E,L,t),t));
  local(tz=subst(serreverse(ellformallog(E,L,t)),t,z));
  local(logcorr=-Pol(intformal(intformal(subst(ellformalpoint(E,L,t)[1],t,tz)-1/z^2)),z));
  local(h=vector(3,i,localpair(if(i==3,X,Q[i]))),h12=(localpair(elladd(E,Q[1],Q[2]))-h[1]-h[2])/2);
  local(B=vector(2,i,(localpair(elladd(E,Q[i],X))-localpair(ellsub(E,Q[i],X)))/4));
  local(C=[h[1][1],h12[1],B[1][1];h12[1],h[2][1],B[2][1];B[1][1],B[2][1],h[3][1]]);
  local(A=[h[1][2],h12[2],B[1][2];h12[2],h[2][2],B[2][2];B[1][2],B[2][2],h[3][2]]);
  local(G=ellpadicheightmatrix(E,p,n,Q),ref=G[1]-s*G[2],tw=ellpadicregulator(T,p,n,[R]));
  local(rho=matdet(C+A)/matdet(C)-1);
  print("d,p,twist,P3,m=", [d,p,T[1..5],R,m]);
  print("C=",C);print("A=",A);
  print("v(base,twist,ortho,anti,det)=", [valuation(C[1..2,1..2]-ref,p),valuation(C[3,3]-tw,p),valuation(C[1..2,3],p),valuation([A[1..2,1..2],A[3,3]],p),valuation(matdet(C),p)]);
  print("rho,ratio=", [rho,lift(Mod(-(1+lift(rho))/8,p))])
}
heights(3,7,10);
heights(19,5,10);
