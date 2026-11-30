\\ Independently sum every ordinary stabilized cylinder at level p^3, with
\\ exact classical plus modular symbols, at three small good ordinary primes.
\\ At p=16231 compute only individual complete weighted branches.
\\ Run: gp -fq quadrature_controls.gp > quadrature_controls.log
default(parisizemax,256000000);

check(ok,message)=if(!ok,error(message));
sym(M,phi,x)=mseval(M,phi,[oo,x]);

quadratic(E,M,phi,p,known) = {
  my(q=p^2,m=p^3,ap=ellap(E,p),unit,ainv,G=Mod(1+p,m));
  my(omega=vector(p-1,r,Mod(r,m)^q),g=Mod(1,m),seen=vector(m));
  my(total3=0,total2=0,power,degree,mass,a,weight,s3,s2,n=0);
  check(ap%p!=0,"ordinary input required");
  unit=select(z->valuation(z,p)==0,polrootspadic('x^2-ap*'x+p,p,3))[1];
  ainv=1/Mod(lift(unit),q);
  for(j=0,q-1,
    weight=binomial(j,2);
    for(r=1,p-1,
      a=lift(g*omega[r]); check(a%p && !seen[a],"duplicate or nonunit numerator");
      seen[a]=1; n++;
      s3=sym(M,phi,a/m); s2=sym(M,phi,(a%q)/q);
      total3+=weight*s3; total2+=weight*s2;
    );
    g*=G;
  );
  check(n==q*(p-1) && g==1,"wrong quotient size");
  mass=ainv^3*total3-ainv^4*total2;
  print("small prime p=",p," a_p=",ap," alpha_mod_p2=",lift(1/ainv)," unit_classes=",n," weighted_symbol_sums_(depth3,depth2)=",[total3,total2]," c2_component_mod_p2=",lift(mass)," c2_full_mod_p2=",lift(mass/2));
  if(known,check(lift(mass/2)==known%q,"archived overconvergent series mismatch"));
};

weighted_branch(E,M,phi,p,b) = {
  my(q=p^2,m=p^3,s0=0,s1=0,v,ap=ellap(E,p));
  check(b>0 && b<q && b%p,"bad branch numerator");
  for(t=0,p-1,v=sym(M,phi,(b+t*q)/m);s0+=v;s1+=t*v);
  check(s0==ap*sym(M,phi,b/q)-sym(M,phi,(b%p)/p),"Hecke distribution failed");
  print("branch p=",p," b=",b," component_sum_s=",s0," component_sum_t_s=",s1," component_sum_t_s_mod_p=",s1%p," full_sum_t_s=",s1/2);
};

run() = {
  my(E=ellinit([0,1,1,-2,0]),M,phi,p=16231);
  [M,phi]=msfromell(E,1);
  check(ellglobalred(E)[1]==389 && E.disc==389 && denominator(phi)==1,"unexpected curve or symbol");
  check(sym(M,phi,1/5)==2 && sym(M,phi,0)==0,"unexpected plus symbol convention");
  print("PARI/GP ",version(),"; E=[0,1,1,-2,0]; msfromell(E,1) connected real period, s(x)=mseval(M,phi,[oo,x]); full real period is twice the connected period. Generator 1+p. Trivial Teichmuller branch.");
  print("Cubic denominator depth: ordinary mass alpha^-3*s(a/p^3) - alpha^-4*s(a/p^2). Quadratic weight binomial(j,2), j the (1+p)-exponent modulo p^2. For odd p it depends only on j mod p^2 modulo p^2.");
  quadratic(E,M,phi,5,115174);
  quadratic(E,M,phi,11,1967888745);
  quadratic(E,M,phi,23,0);
  for(i=1,5,weighted_branch(E,M,phi,p,[1,1+p,1234567,p^2\2,p^2-1][i]));
  print("PASS: exact coverage at three small primes, two archived high-precision comparisons, and five individual Hecke branch-distribution controls. Large prime full c2 is not computed here.");
};
iferr(run(),err,print("ERROR: ",err);quit(1));
quit(0)
