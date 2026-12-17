ss(id,a,p,V,layers)={
  my(E=ellinit(a),T=elltors(E)[1],Tam=ellglobalred(E)[3],ci=1+(E.disc>0),M,f);
  if(ellap(E,p)!=0,error("supersingular"));
  [M,f]=msfromell(E,1);
  my(R=ellpadicregulator(E,p,9,V)/log(1+p+O(p^12))^2,H=[p-1,2*p;2,1-p]*Col(R));
  print("id,p,Tam,T,cinf,mixed=", [id,p,Tam,T,ci,H]);
  for(n=1,layers,
    my(m=p^n,h=m*p,g=Mod(1+p,h),z=Mod(1,h),mu=znprimroot(h)^m,S=0,D=p^max(1,n-1));
    for(j=0,m-1,
      my(w=z);
      for(i=1,(p-1)/2,S+=2*binomial(j,2)*mseval(M,f,[oo,lift(w)/h]);w*=mu);
      z*=g
    );
    my(A=S/if(n==1,1,p),B=ci*if(n==1,-H[1],if(n==2,H[2],H[1])));
    print("n,raw,mod,obs,old,Tam_only,corrected=", [n,S,D,A%D,lift(B)%D,lift(B*Tam)%D,lift(B*Tam/T^2)%D])
  )
}
ss("794a1",[1,0,1,-3,2],11,[[1,0],[-1,2]],3);
ss("446d1",[1,-1,0,-4,4],19,[[2,0],[1,0]],2);
ss("664a1",[0,0,0,-7,10],23,[[1,2],[3,4]],1);
ss("1615a1",[1,0,0,-215,1192],41,[[9,-2],[-1,38]],1);
