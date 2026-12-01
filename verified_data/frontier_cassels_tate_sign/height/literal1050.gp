check()={
  my(E=ellinit([1,1,0,5250,112500]),G=ellglobalred(E),rk=ellrank(E),tors=elltors(E)[1],M,S);
  my(local=vector(matsize(G[4])[1],i,my(l=G[4][i,1],red=elllocalred(E,l));[l,red[1],red[2],red[4]]));
  my(realcomp=if(E.disc>0,2,1),unit=G[3]/tors^2);
  [M,S]=msfromell(E,1);
  my(digit=mseval(M,S,[oo,0]));
  print("PARI ",version());
  print("1050c1 model ",E[1..5],", N ",G[1],", discriminant ",E.disc,", real components ",realcomp);
  print("rank bounds ",rk[1..2],", torsion order ",tors,", local [prime,f,Kodaira code,c] ",local);
  print("Tamagawa product ",G[3],", L(E,1)/full period ",digit,", Tamagawa product/torsion^2 ",unit);
  if(G[1]!=1050 || rk[1..2]!=[0,0] || tors!=2 || G[3]!=8 || realcomp!=1 || digit!=2 || digit!=unit || elllocalred(E,5)[1]!=2,error("literal 1050c1 check failed"));
  my(q=11,a=ellap(E,q),order=ellcard(ellinit(E,q)));
  print("good ordinary nonanomalous [q,a_q,#E(F_q),digit mod q] ",[q,a,order,lift(Mod(digit,q))]);
  if(G[1]%q==0 || a%q==0 || order%q==0 || a!=-4 || order!=q+1-a || Mod(digit-unit,q)!=0,error("good-prime rank-zero check failed"));
  if(digit*tors^2/G[3]!=1,error("BSD order mismatch"));
};
check();print("PASS");quit;
