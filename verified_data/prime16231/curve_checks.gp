\\ Local invariants and an arithmetic comparison value; this never evaluates L_16231.
\\ On the minimal model, P and Q are the full Mordell-Weil basis.
default(parisizemax, 480000000);
check(ok,msg) = if(!ok,error(msg));
runchecks() = {
  my(E=ellinit([0,1,1,-2,0]), P=[[0,0],[1,0]], p=16231, n=6);
  my(ap=ellap(E,p), h=log(1+p+O(p^n)), R, alpha, expected, Rlow);
  my(card=1+p+sum(x=0,p-1,kronecker(1+4*(x^3+x^2-2*x),p)));
  check(isprime(p) && E.disc==389 && ellglobalred(E)[1]==389,"wrong prime or curve");
  check(card==16104 && ap==p+1-card && ap==128,"ordinary point count");
  check(ellap(E,2)==-2 && kronecker(-4,p)==-1,"irreducible Frobenius certificate");
  print("PARI ",version(),"; model ",E[1..5],"; prime ",p,"; points ",card,"; a_p ",ap);
  print("basis ",P,"; Tamagawa product ",ellglobalred(E)[3],"; rational torsion ",elltors(E)[1]);
  alpha=select(z->valuation(z,p)==0,polrootspadic('x^2-ap*'x+p,p,n))[1];
  R=ellpadicregulator(E,p,n,P); Rlow=ellpadicregulator(E,p,4,P);
  check(valuation(R,p)==3 && valuation(R-Rlow,p)>=padicprec(Rlow,p),"regulator mismatch");
  expected=(1-1/alpha)^2*R/h^2;
  check(padicprec(expected,p)>=2 && valuation(expected,p)==1,"inadequate comparison precision");
  print("alpha = ",alpha,"; regulator = ",R);
  print("regulator / log(1+p)^2 = ",R/h^2);
  print("arithmetic side for Sha order 1 = ",expected);
  print("predicted c2/p mod p only = ",lift(Mod(lift(expected/p),p)));
  print("stock dense matrix minimal bytes = ",8*(2*527539+4-1)^2);
};
iferr(runchecks(),e,print("FAILED ",e);quit(1));
quit(0)
