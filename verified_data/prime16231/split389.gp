\\ Direct classical finite sum on the multiplicative prime, no ordinary p-stabilization.
\\ PARI gives the plus symbol for the identity-component period; divide by 2 for both components.
default(parisizemax, 480000000);
check(ok,msg) = if(!ok,error(msg));
splitcheck() = {
  my(E=ellinit([0,1,1,-2,0]),p=389,h=log(1+p+O(p^9)),P=[[0,0],[1,0]]);
  my(M,phi, mass=vector(p), qT, ell, R, j, u, raw=vector(4), v, FG, u2, Rmanual);
  my(modulus=p^2, num=0, start=getwalltime());
  [M,phi]=msfromell(E,1);
  check(E.disc==p && ellap(E,p)==1 && ellglobalred(E)[3]==1,"not the required split model");
  check(denominator(phi)==1 && mseval(M,phi,[oo,0])==0,"symbol integrity");
  for(a=1,modulus-1,
    if(a%p,
      u=lift(Mod(a,modulus)^(p-1));
      j=lift(Mod(-((u-1)/p),p));
      mass[j+1]+=mseval(M,phi,[oo,a/modulus]);
      num++
    )
  );
  check(num==p*(p-1),"unit count");
  for(k=0,3,raw[k+1]=sum(i=0,p-1,binomial(i,k)*mass[i+1])/2);
  v=vector(4,k,lift(Mod(raw[k],p)));
  check(v[1]==0 && v[2]==0 && v[3]==0 && v[4]!=0,"finite-layer certificate failed");
  print("PARI ",version(),"; model ",E[1..5],"; p ",p,"; a_p ",ellap(E,p));
  print("exact sum over ",num," units mod ",modulus," (full period), coefficients 0..3: ",raw);
  print("Iwasawa coefficients modulo 389: ",v,"; direct wall ms ",getwalltime()-start);
  qT=ellinit(E[1..5],O(p^9)).tate[3]; ell=log(qT)/valuation(qT,p);
  R=ellpadicregulator(E,p,6,P);
  FG=ellpadicheightmatrix(E,p,6,P); u2=ellinit(E[1..5],O(p^9)).tate[1];
  Rmanual=matdet(FG[1]+(1/(u2*log(qT))-ellpadics2(E,p,6))*FG[2]);
  check(valuation(Rmanual-R,p)>=4 && padicprec(Rmanual,p)>=4,"canonical split pairing");
  check(valuation(qT,p)==1 && valuation(ell/h,p)==0 && valuation(R/h^2,p)==0,"valuation check");
  print("Tate q = ",qT,"; L-invariant/log(1+p) = ",ell/h);
  print("Schneider regulator = ",R,"; normalized = ",R/h^2);
  print("product modulo 389 = ",lift(Mod(lift(ell*R/h^3),p)));
  check(padicprec(ell*R/h^3,p)>=1 && valuation(ell*R/h^3-v[4],p)>=1,"arithmetic comparison");
};
iferr(splitcheck(),e,print("FAILED ",e);quit(1));
quit(0)
