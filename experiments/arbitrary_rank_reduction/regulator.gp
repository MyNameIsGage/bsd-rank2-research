\\ 234446a1. Run gp -q -f -s 128M regulator.gp or use regulator.py to check receipts.
\\ The GP scan is independent of the modular symbols and analytic coefficient.
default(realprecision,60);
model=[1,-1,0,-79,289];
basis=[[6,-1],[4,3],[5,-2],[8,7]];
E=ellinit(model);
red=ellglobalred(E);
tam=red[3];
bound=500;

guard(ok,msg)=if(!ok,error(msg));
residue(a,p,n) = {
  guard(valuation(a,p)>=0 && padicprec(a,p)>=n,"insufficient integral digits");
  lift(Mod(a,p^n));
};

curvecheck() = {
  my(rb=ellrank(E,0,basis), sat=ellsaturation(E,basis,14), tor=elltors(E));
  my(archreg=matdet(ellheightmatrix(E,basis)),ar=ellanalyticrank(E));
  guard(red[1]==234446 && ellminimalmodel(E).disc==E.disc,"conductor or minimality");
  guard(vecmin(ellisoncurve(E,basis)) && rb[1]==4 && rb[2]==4,"points or rank");
  guard(sat==basis && tor[1]==1 && tam==2,"saturation, torsion or Tamagawa");
  guard(E.disc==468892 && ellrootno(E)==1,"discriminant or root number");
  guard(valuation(E.disc,117223)==1 && ellap(E,117223)==1,"multiplicative witness");
  guard(ar[1]==4 && abs(ar[2]/(4!*ellbsd(E)*archreg)-1)<10^-30,"analytic sanity check");
  print("PARI ", version());
  print("234446a1 model ",model);
  print("Cremona points ",basis);
  print("Minimal discriminant ",E.disc,", conductor and local data ",red);
  print("Traces at 2 and 117223 ",[ellap(E,2),ellap(E,117223)]);
  print("Global root number ",ellrootno(E),", torsion ",tor);
  print("ellrank bounds ",rb[1..2],", ellsaturation(B,14) unchanged ",sat==basis);
  print("Connected real period ",E.omega[1]);
  print("Full real period ",2*E.omega[1]);
  print("Archimedean regulator on Cremona points ",archreg);
  print("Numerical analytic rank and derivative ",ar);
  print("Numerical BSD quotient ",ar[2]/(4!*ellbsd(E)*archreg));
  print("All ordinary primes from 5 through ",bound," compared at n=10 and 14.");
  print("Additional projected height determinant at 5, 7, 11, 13 and all nonunit R.");
};

\\ Unit root is chosen by valuation, not by the ordering of the roots.
ordinary(p,a,n) = {
  my(roots=polrootspadic('x^2-a*'x+p,p,n),alpha,eps,L,R,v,V,prod,H,D);
  alpha=if(valuation(roots[1],p)==0,roots[1],roots[2]);
  guard(residue(alpha,p,1)==a%p,"alpha branch");
  eps=(1-1/alpha)^2;
  L=log(1+p+O(p^n));
  R=ellpadicregulator(E,p,n,basis)/L^4;
  guard(R!=0,"regulator unresolved");
  v=valuation(R,p); V=valuation(eps,p);
  prod=tam*eps*R;   \\ multiply before reducing, including anomalous rows
  if(p<=13 || v!=0,
    H=ellpadicheightmatrix(E,p,n,basis);
    D=matdet((H[1]-ellpadics2(E,p,n)*H[2])/L);
    guard(residue(D/p^v,p,3)==residue(R/p^v,p,3),"projected determinant"));
  [v,residue(R/p^v,p,3),residue(alpha,p,2),V,residue(eps,p,2),residue(prod,p,2)];
};

\\ For the v2 image lemma, take ell=117223 and this auxiliary Frobenius.
witness(p) = {
  my(t,disc);
  forprime(q=3,1000,
    if(q==p || red[1]%q==0,next);
    t=ellap(E,q); disc=t^2-4*q;
    if(kronecker(disc,p)==-1,return([q,t,disc])));
  error("no nonsquare Frobenius witness");
};

scan() = {
  my(a,vals,w);
  print("p,ap,m,kind,vR,Runit_mod_p3,alpha_mod_p2,v_eps,eps_mod_p2,product_mod_p2,witness_ell,witness_ap,witness_disc");
  forprime(p=5,bound,
    guard(red[1]%p,"unexpected bad reduction");
    a=ellap(E,p);
    if(a%p==0,print(p,",",a,",",p+1-a,",supersingular,,,,,,,,,");next);
    vals=ordinary(p,a,10);
    guard(vals==ordinary(p,a,14),"precision mismatch");
    w=witness(p);
    print(p,",",a,",",p+1-a,",ordinary,",strjoin(apply(y->Str(y),concat(vals,w)),",")));
  print("DONE");
};

iferr(curvecheck();scan(),err,print("FAILED ",err);quit(1));
quit;
