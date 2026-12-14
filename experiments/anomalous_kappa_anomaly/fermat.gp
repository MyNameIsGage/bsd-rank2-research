\\ Independent exact-rational leading-digit replay. No p-adic height/log calls.
\\ Driver supplies rows [index,M,S,c] in the combined candidate order.
\\ For W in Gamma_1, H(W) mod p = -FermatQuotient(numerator(x(W))).
fq(W,p) = {
  my(a=numerator(W[1]));
  if(a%p==0 || denominator(W[1])%p,error("not formal"));
  -(lift(Mod(a,p^2)^(p-1))-1)/p;
};

shortlog(W,p) = {
  my(t=-W[1]/W[2]);
  if(valuation(t,p)<1,error("not in kernel"));
  Mod(t/p,p^2);
};

checkrow(row,M,S,c) = {
  my(label,N,aa,B,p,m,r,E,F,W,A,v,z,Q,b=0,j=0,digit=-1);
  [label,N,aa,B,p,m]=row; E=ellinit(aa); r=#B;
  F=vector(r,i,[0]);
  for(i=1,r,for(k=1,r,if(S[k,i],F[i]=elladd(E,F[i],ellmul(E,B[k],M*S[k,i])))));
  W=F; W[1]=ellmul(E,F[1],p);
  v=vector(r,i,fq(W[i],p));
  A=matrix(r,r,i,k,if(i==k,v[i],0));
  for(i=1,r,for(k=1,i-1,A[i,k]=(fq(elladd(E,W[i],W[k]),p)-v[i]-v[k])/2;A[k,i]=A[i,k]));
  A=Mod(A,p)/M^2;
  z=vector(r,i,my(t=shortlog(W[i],p)); (t+E.a1*p*t^2/2)/M)~;
  if(lift(z[1])%p==0 && matdet(A)!=0,
    for(k=2,r,if(lift(z[k])%p,j=k;break));
    if(!j,error("missing split pivot"));
    b=lift(Mod(lift(z[1])/p,p)/lift(z[j])); if(2*b>p,b-=p);
    \\ In the split case every log is in pZ_p. Reducing the integer
    \\ coefficients of f_1-b f_j mod p preserves its log mod p^2 and pivot.
    my(vv=centerlift(Mod(S[,1]-b*S[,j],p)));
    Q=[0]; for(i=1,r, Q=elladd(E,Q,ellmul(E,B[i],vv[i])));
    Q=ellmul(E,Q,p*M);
    if(valuation(denominator(Q[1]),p)<6,error("log adjustment"));
    \\ log_p(a)/L = -((a^(p-1)-1)/p) mod p^2 if this quotient is in pZ_p.
    digit=(lift(Mod(numerator(Q[1]),p^3)^(p-1))-1)/p;
    if(digit%p,error("split numerator"));
    digit=lift(Mod(digit,p^2)*lift(matdet(A))/(M*c)^2));
  print([label,p,lift(Vec(z)),vector(r,i,lift(Vec(A[i,]))),j,b,digit]);
};

data=concat(readvec("candidates.txt"),readvec("holdout.txt"));
