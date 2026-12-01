curve(q)={
  my(E=ellinit([0,1,1,-2,0]), N=ellglobalred(E), a=ellap(E,q),P=[[0,0],[1,0]],v=elllocalred(E,389),compact=ellrank(E));
  if(!isprime(q) || E.disc!=389 || N[1]!=389 || N[3]!=1 || compact[1]!=2 || compact[2]!=2 || elltors(E)[1]!=1,error("curve checks"));
  print("model ",[E.disc,N[1],N[3],v[2],compact[1],compact[2],elltors(E)[1],if(E.disc>0,2,1)]);
  if(a%q==0||a%q==1,error("requires ordinary nonanomalous"));
  my(logg=log(1+q+O(q^9)),rg=ellpadicregulator(E,q,3,P)/logg^2);
  if(padicprec(rg,q)<2,error("second height precision"));
  print("height ",[q,a,padicprec(rg,q),valuation(rg,q),lift(Mod(lift(rg),q^2))]);
  forprime(r=2,1000, if(r==389||r==q,next); my(ar=ellap(E,r),D=ar^2-4*r);
    if(kronecker(D,q)==-1,print("frobenius ",[r,ar,D,kronecker(D,q)]); return()));
  error("missing irreducible Frobenius")
};
iferr(curve(eval(getenv("AUDIT_PRIME"))),e,print(e);quit(1));quit

