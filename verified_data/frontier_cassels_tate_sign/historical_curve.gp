\\ Positive full real period and the ordered points in Example 9.1.3.
read("verified_data/frontier_calibration_and_iwasawa/calibration/weights.gp");
rowAt(E,B,p) = {
  my(F=ellinit(E[1..5],p), w=weight(E,5,p));
  [p,w[3],w[7],vector(2,j,elllog(F,ellmul(F,B[j],w[2]/5),w[5],5))];
};
choosePair(E,B) = {
  my(rows=List(),first,N=ellglobalred(E)[1]);
  forprime(p=11,400,
    if(p%5!=1 || N%p==0 || (p+1-ellap(E,p))%5,next);
    my(F=ellinit(E[1..5],p));
    if(sum(j=1,#F.cyc,F.cyc[j]%5==0)!=1,next);
    my(row=rowAt(E,B,p));
    if(row[4]==[0,0],next);
    if(!#rows,listput(rows,row);next);
    first=rows[1];
    if(matdet(Mat([first[4],row[4]]~))%5,return([first,row])));
  error("no independent rows up to search bound");
};
run() = {
  my(E=ellinit([1,0,1,0,2]),B=[[-1,1],[0,1]],G=ellglobalred(E),q=5);
  my(ci=if(E.disc>0,2,1),tt=elltors(E)[1],ap=ellap(E,q),alpha=Mod(ap,q));
  my(rows=choosePair(E,B),v=matrix(2,2,i,j,rows[i][4][j]),D=Mod(matdet(v)^2*rows[1][3]*rows[2][3],5));
  my(p=rows[1][1],l=rows[2][1],logs=vector(2),n=p*l,M,S,delta=0,disks=vector(5));
  [M,S]=msfromell(E,1);
  for(i=1,2,my(t=rows[i][1],g=rows[i][2],w=1);logs[i]=vector(t-1);for(j=0,t-2,logs[i][w]=j%5;w=w*g%t));
  for(a=1,(n-1)/2,if(gcd(a,n)==1,delta+=2*mseval(M,S,[oo,a/n])*logs[1][a%p]*logs[2][a%l]/ci));
  for(j=0,4,for(u=1,24,if(u%5 && Mod(u,25)^4==Mod(6,25)^(4*j),
    disks[j+1]+=(alpha^-2*mseval(M,S,[oo,u/25])-alpha^-3*mseval(M,S,[oo,u/5]))/ci)));
  my(c2=sum(j=0,4,binomial(j,2)*disks[j+1]),Rg=ellpadicregulator(E,5,10,B)/log(6+O(5^12))^2,eps=(1-alpha^-1)^2);
  my(rhs=Mod(G[3]/tt^2,5),kappa=Mod(delta,5)/D,vertical=c2/(eps*Mod(lift(Rg+O(5)),5)));
  print("PARI ",version()," model ",E[1..5]," basis ",B);
  print("N, discriminant, real components, Tamagawa, torsion, a5, rank interval ",[G[1],E.disc,ci,G[3],tt,ap,ellrank(E)[1..2]]);
  my(witness=0);
  forprime(h=3,100,if(G[1]%h && h!=q && kronecker(ellap(E,h)^2-4*h,q)==-1,witness=h;break));
  if(!witness || valuation(E.c4,2)!=0 || valuation(E.disc,2)%5==0,error("residual image check failed"));
  print("multiplicative prime 2: v2(c4), v2(Delta); irreducible Frobenius prime, trace, discriminant mod 5 ",[valuation(E.c4,2),valuation(E.disc,2),witness,ellap(E,witness),(ellap(E,witness)^2-4*witness)%5]);
  print("locals [prime, root, weight, ordered row] ",rows," det(U), D ",[matdet(v)%5,lift(D)]);
  print("full-period integer, residual digit, kappa, Tamagawa/torsion^2 ",[delta,delta%5,lift(kappa),lift(rhs)]);
  print("full-period disk masses, c2, Rgamma, Euler, c2/(Euler*Rgamma) mod 5 ",[lift(disks),lift(c2),lift(Rg+O(5)),lift(eps),lift(vertical)]);
  if(!D || !c2 || kappa!=rhs || vertical!=rhs,error("calibration mismatch"));
  print("PASS");
};
iferr(run(),err,print(err);quit(1));
quit;
