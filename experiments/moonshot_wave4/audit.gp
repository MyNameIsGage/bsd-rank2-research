\\ All first signed digits computed from the p^2 units without a lift of a generator.
setrand(1);
probe(model,V,p)={
  my(E=ellinit(model),G=ellglobalred(E),c=if(E.disc>0,2,1),m=p^2);
  if(G[1]%p==0 || ellap(E,p)!=0 || G[3]%p==0 || elltors(E)[1]!=1,error("hypotheses"));
  if(ellrank(E)[1..2]!=[2,2] || !vecmin(ellisoncurve(E,V)),error("points"));
  my(M=msfromell(E,1),C=vector(3),D=vector(p),j,s,z);
  for(a=1,m-1,if(a%p,
    j=lift((Mod(a,m)^(p-1)-1))/p; j=(-j)%p;
    if(Mod(a,m)^(p-1)!=Mod(1+p,m)^((p-1)*j),error("log"));
    s=mseval(M[1],M[2],[oo,a/m]); D[j+1]+=s;
    for(k=0,2,C[k+1]+=binomial(j,k)*s)
  ));
  my(digits=lift(Mod(C,p)),R=vector(2),t);
  if(digits[1..2]!=[0,0],error("lower"));
  for(i=1,2,
    t=5+5*i;
    my(T=ellpadicregulator(E,p,t,V)/log(1+p+O(p^(t+2)))^2);
    for(k=1,2,if(valuation(T[k],p)<0 || padicprec(T[k],p)<4,error("precision")));
    R[i]=vector(2,k,lift(T[k]+O(p^4)))
  );
  if(R[1]!=R[2],error("drift"));
  my(b=(c*R[1][1])%p,obs=digits[3],ratio=if(b,lift(Mod(obs,p)/b),-1));
  print("N p Tam cinf C Cmod Rmodp4 bare obs ratio Legendre Tam_scaled => ",[G[1],p,G[3],c,C,digits,R[1],b,obs,ratio,kronecker(ratio,p),(b*G[3])%p]);
  print("bins ",D);
};
probe([0,1,1,-3,0],[[0,0],[-2,1]],5);
probe([0,1,1,2,2],[[-1,0],[0,1]],5);
probe([1,0,1,-3,2],[[1,0],[-1,2]],11);
probe([1,-1,0,-4,4],[[2,0],[1,0]],19);
probe([0,0,0,-7,10],[[1,2],[3,4]],23);
probe([0,-1,1,0,2],[[0,1],[3,4]],47);
probe([0,1,1,-12,12],[[3,3],[1,1]],43);
probe([1,0,1,-5,0],[[-1,2],[3,2]],47);
probe([1,0,1,-3,2],[[1,0],[-1,2]],41);
print("rank guard N, interval ",[ellglobalred(ellinit([0,1,1,-31,57]))[1],ellrank(ellinit([0,1,1,-31,57]))[1..2]]);
print("END-AUDIT");
