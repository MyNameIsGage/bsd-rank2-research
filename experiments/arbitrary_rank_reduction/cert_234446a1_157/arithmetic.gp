\\ Offline certificate of the arithmetic inputs for 234446a1 at 157.
\\ Run gp -q -f -s 128M arithmetic.gp in this directory.
\\ Question: does the two-digit sigma formula using exact x-coordinates
\\ give the same normalized Gram matrix as the ordinary PARI projection
\\ at 157 and at the controls 7, 11? Budget 75 seconds for the whole run.
\\ No modular symbols, p-adic L-values, or external data files are read.
model = [1,-1,0,-79,289];
P = [[6,-1],[4,3],[5,-2],[8,7]];
E = ellinit(model);
check(ok,msg) = if(!ok,error(msg));

localchecks() = {
  my(R=ellglobalred(E),B=ellrank(E,0,P),tors=elltors(E),a);
  check(R[1]==234446 && ellminimalmodel(E).disc==468892 && E.disc==468892,"minimal model");
  check(R[3]==2 && R[4]==[2,1;117223,1],"conductor/Tamagawa");
  check(elllocalred(E,2)[4]==2 && elllocalred(E,117223)[4]==1,"local factors");
  check(ellap(E,2)==-1 && ellap(E,117223)==1 && valuation(E.disc,117223)==1,"multiplicative");
  check(tors[1]==1 && vecmin(ellisoncurve(E,P)) && B[1..2]==[4,4],"points/rank/torsion");
  print("PARI ",version(),", E = ",model,", points = ",P);
  print("minimal discriminant = ",E.disc,", ellglobalred = ",R);
  print("bad traces at 2,117223 = ",[ellap(E,2),ellap(E,117223)],", torsion order = ",tors[1],", ellrank bounds = ",B[1..2]);
  for(i=1,5,
    my(r=[2,3,5,7,157][i],q=[3,5,3,5,11][i]);
    a=ellap(E,q);
    check(isprime(r) && isprime(q) && q!=r && R[1]%q,"Frobenius place");
    check(#polrootsmod('x^2-a*'x+q,r)==0,"reducible");
    print("irreducible [r,q,a_q,a_q^2-4q] = ",[r,q,a,a^2-4*q]));
};

saturation() = {
  my(p=157,A=matrix(4,4));
  for(j=1,4,
    my(q=[1429,1867,1901,2467][j],F=ellinit(model,q),m=ellcard(F),T,Q);
    check(isprime(q) && E.disc%q && valuation(m,p)==1,"auxiliary group");
    T=ellmul(F,Mod(P[1],q),m/p);
    check(T!=[0] && ellmul(F,T,p)==[0],"generator");
    for(i=1,4,
      Q=ellmul(F,Mod(P[i],q),m/p);
      A[j,i]=elllog(F,Q,T,p);
      check(ellmul(F,T,A[j,i])==Q,"discrete logarithm"));
    print("reduction [q,m,T,row] = ",[q,m,lift(T),A[j,]]));
  print("det(reductions) mod 157 = ",matdet(A)%p);
  check(matdet(A)%p!=0,"index");
};

\\ For x([M]Q)=a/d^2, compute (log(a)+s*d^2/a)/(M^2*log(1+p)).
\\ Both logarithms are evaluated by integer arithmetic modulo p^3.
height2(Q,M,p,s) = {
  my(xx=ellmul(E,Q,M)[1],a=numerator(xx),d2=denominator(xx),z,k);
  check(a%p && d2%(p^2)==0 && issquare(d2),"formal denominator");
  z=Mod(a,p^3)^(p-1)-1;
  k=lift((z-z^2/2)/(p-1)+s*d2/Mod(a,p^3));
  check(k%p==0,"log divisibility");
  Mod(k/p,p^2)/((1-p/2)*M^2);
};

res(x,p,n) = {
  check(valuation(x,p)>=0 && padicprec(x,p)>=n,"p-adic precision");
  lift(Mod(x,p^n));
};

regulator(p) = {
  my(a=ellap(E,p),m=p+1-a,M=lcm(m,2),F,A,B,s,U,G,D,al,eps);
  check(isprime(p) && E.disc%p && a%p && M%p,"ordinary nonanomalous");
  F=(Mod(1,p)*(1+E.b2/4*'u^2+E.b4/2*'u^4+E.b6/4*'u^6))^((p-1)/2);
  A=polcoef(F,p-1); B=polcoef(F,p+1);
  check(A==Mod(a,p),"Hasse coefficient");
  s=lift(-B/A);
  U=vector(4,i,height2(P[i],M,p,s));
  G=matrix(4,4);
  for(i=1,4,
    G[i,i]=U[i];
    for(j=i+1,4,
      G[i,j]=(height2(elladd(E,P[i],P[j]),M,p,s)-U[i]-U[j])/2;
      G[j,i]=G[i,j]));
  D=Mod(matdet(lift(G)),p^2);  \\ Integer determinant avoids division by nonunits.
  al=Mod(a,p^2)-p/Mod(a,p^2);
  check(al^2-a*al+p==0 && lift(al)%p!=0,"unit root");
  eps=(1-1/al)^2;
  print("p = ",p,", [a_p,m,M,A,B,s] = ",[a,m,M,lift(A),lift(B),s]);
  print("normalized Gram matrix mod p^2 = ",lift(G));
  print("[alpha,epsilon,R_gamma,2*epsilon*R_gamma] mod p^2 = ",lift([al,eps,D,2*eps*D]));
  if(p==157,
    check(a==9 && lift(D)%p==0 && lift(D)!=0,"valuation at 157");
    print("R_gamma/p and 2*epsilon*R_gamma/p mod p = ",[lift(D)/p,lift(2*eps*D)/p]));
  foreach([9,14],n,
    my(L=log(1+p+O(p^n)),S=ellpadics2(E,p,n),H=ellpadicheightmatrix(E,p,n,P),R);
    R=ellpadicregulator(E,p,n,P)/L^4;
    check(res(S,p,1)==s,"sigma constant");
    check(matrix(4,4,i,j,res((H[1][i,j]-S*H[2][i,j])/L,p,2))==lift(G),"projected matrix");
    check(res(R,p,2)==lift(D),"regulator");
    print("PARI n = ",n,", slope and Gram matrix agree, R_gamma mod p^4 = ",res(R,p,4)));
};

iferr(localchecks();saturation();foreach([157,7,11],p,regulator(p)),err,print("FAILED ",err);quit(1));
print("PASS");
quit;
