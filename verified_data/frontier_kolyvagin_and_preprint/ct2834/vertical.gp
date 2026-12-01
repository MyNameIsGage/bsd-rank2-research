\\ Independent full-period calculation on the ordinary trivial-character branch.
heights(F,B,prec)={
  my(glog=log(6+O(5^(prec+3))),n=#B);
  my(R=ellpadicregulator(F,5,prec,B)/glog^n);
  my(H=matrix(n,n),Q);
  for(i=1,n,H[i,i]=ellpadicregulator(F,5,prec,[B[i]])/glog);
  for(i=1,n,for(j=i+1,n,Q=elladd(F,B[i],B[j]);H[i,j]=(ellpadicregulator(F,5,prec,[Q])/glog-H[i,i]-H[j,j])/2;H[j,i]=H[i,j]));
  if(valuation(R-matdet(H),5)<prec-2,error("height polarization fails"));
  print("height ",[prec,matrix(n,n,i,j,lift(H[i,j]+O(5^4))),lift(R+O(5^4))]);
};
measure(E)={
  my(M,S,a=ellap(E,5),alpha=Mod(a,5),disks=vector(5),j,x,par,unit);
  [M,S]=msfromell(E,1);
  my(mass=mseval(M,S,[oo,0]));
  if(valuation(mass,5)!=2,error("unexpected mass valuation"));
  for(u=1,12,if(u%5,
    j=0;while(lift(Mod(6,25)^(4*j))!=lift(Mod(u,25)^4),j++);
    x=2*mseval(M,S,[oo,u/25]);par=2*mseval(M,S,[oo,u/5]);
    disks[j+1]+=alpha^-2*x-alpha^-3*par));
  unit=lift((1-alpha^-1)^2*(mass/25));
  print("measure ",[a,mass,unit,lift(disks),vector(5,k,lift(sum(j=0,4,binomial(j,k-1)*disks[j+1])))]);
};
run()={
  my(E=ellinit([1,-1,1,-8109,-279017]),F=ellinit([1,0,0,-607,5721]),B=[[-10,109],[-28,45]]);
  for(i=1,#B,if(!ellisoncurve(F,B[i]),error("basis point off curve")));
  for(i=1,2,my(A=if(i==1,E,F),G=ellglobalred(A));
    print("curve ",[i,G[1],G[3],elltors(A)[1],ellap(A,5),A.disc,vector(3,j,elllocalred(A,[2,13,109][j]))]));
  print("residual discriminants ",vector(5,i,my(l=[3,7,11,17,19][i],a=ellap(E,l));[l,a,lift(Mod(a^2-4*l,5))]));heights(F,B,8);heights(F,B,12);measure(E);
};
run();
quit;
