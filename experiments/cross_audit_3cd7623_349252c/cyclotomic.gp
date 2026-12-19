read("ray.gp");
\\ A is an external recognition candidate. All further operations here are exact.
data(P,p)={
  my(B=Vecrev(subst(P,x,1+x),p-1),v=vecmin(vector(p-1,i,if(B[i],i-1+(p-1)*valuation(B[i],p),+oo))));
  [B,v,if(v==3,B[4]%p,0)]
}
cyclo(d,p,A)={
  my(E=ellinit([0,1,1,-4,2]),D=p^2,T=ellminimalmodel(elltwist(E,-d)),a=ellap(E,p));
  my(M,f,U,g,V,h,R=Mod(x,polcyclo(p)),S=0,W=0,b,L);
  [M,f]=msfromell(E,1); [U,g]=msfromell(E,-1);
  if(p==7,[V,h]=msfromell(T,1));
  for(i=1,D,if(i%p,
    L=R^raylog(i,p);S+=L*mseval(M,f,[oo,i/D]);
    b=sum(j=1,d-1,kronecker(-d,j)*mseval(U,g,[oo,i/D+j/d]));
    if(p==7 && b!=mseval(V,h,[oo,i/D]),error("minus scale"));
    W+=L*b
  ));
  print("d,p,a_p,twist,discriminant ratio=",[d,p,a,T[1..5],T.disc/E.disc]);
  for(i=1,3,my(B=lift([S,W,S*W][i]));print("symbol",i,"=",B," ",data(B,p)));
  my(C=data(lift(S*W),p));
  if(C[2]!=3,error("cyclotomic order"));
  if(A,
    my(J=data(A,p),e=Mod(1-1/a,p)^2);
    print("A_candidate=",A," ",J);
    print("Euler,cyclo,one-sided,ratio=",lift([e,Mod(C[3]/a^4,p),e*J[3]/a^2,e*J[3]*a^2/C[3]]))
  )
}
cyclo(3,7,-5-5*x-5*x^2-10*x^3-4*x^4-6*x^5);
cyclo(19,5,0);
