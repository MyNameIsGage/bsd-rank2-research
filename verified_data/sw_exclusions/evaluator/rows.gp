\\ The caller sets model, p and the list reps of SL2(Z) representatives.
cusp(a,b)=if(b==0,oo,a/b);
shifted(x,t)=if(x==oo,oo,(x+t)/p);
dilated(x)=if(x==oo,oo,p*x);

make_rows() = {
  my(E=ellinit(model), N=ellglobalred(E)[1], M, phi, a=ellap(E,p));
  my(q=p^2, m=p^3, unit, invunit, nc=if(E.disc>0,2,1));
  my(symbols, den, K, F='x^p-1, s,t, raw, inf, B,H, probes);
  if(N%p==0 || a%p==0,error("requires good ordinary p"));
  [M,phi]=msfromell(E,1);
  symbols=vector(#reps,i,my(v=reps[i]); mseval(M,phi,[cusp(v[1],v[3]),cusp(v[2],v[4])]));
  den=denominator(symbols);
  if(den%p==0,error("p divides the classical symbol denominator"));
  unit=select(z->valuation(z,p)==0,polrootspadic('x^2-a*'x+p,p,4))[1];
  invunit=1/Mod(lift(unit),q);
  print([version(),N,E.disc,nc,a,lift(1/invunit),den,den*symbols]);
  K=Polrev(vector(p,i,if(i==1,Mod(0,p),-1/Mod(i-1,p))));
  for(i=1,#reps,
    my(v=reps[i]);
    s=cusp(v[1],v[3]); t=cusp(v[2],v[4]);
    raw=vector(p,j,den*mseval(M,phi,[shifted(s,j-1),shifted(t,j-1)]));
    inf=den*mseval(M,phi,[dilated(s),dilated(t)]);
    if(denominator(raw)!=1 || denominator(inf)!=1 || vecsum(raw)+inf!=a*den*symbols[i],
      error("Hecke sum or integrality at row ",i));
    B=raw%p;
    H=liftall(Vecrev((Polrev(B)*K)%F,p));
    my(x=(47*i+13)%p);
    if(lift(sum(j=1,p,if(j-1==x,0,B[j]/Mod(j-1-x,p))))!=H[1+x],
      error("cyclic kernel at row ",i));
    print([vecsum(raw)%p,sum(j=1,p,(j-1)*raw[j])%p,inf%p,B,H]);
  );
  probes=Set([1,p+1,q\2,q-1,1+(q\3)*2]);
  print(vector(#probes,i,my(b=probes[i]);[b,den*mseval(M,phi,[oo,b/q]),
    sum(t=0,p-1,t*den*mseval(M,phi,[oo,(b+t*q)/m]))%p]));
  \\ Direct integration of all depth-three cylinders independently of the rows.
  if(p<=23,
    my(total=Mod(0,q),g=Mod(1,m),teich=vector(p-1,i,Mod(i,m)^q));
    for(j=0,q-1,
      for(i=1,p-1,
        my(b=lift(g*teich[i]));
        total+=binomial(j,2)*(invunit^3*mseval(M,phi,[oo,b/m])
                                 -invunit^4*mseval(M,phi,[oo,(b%q)/q]))/nc);
      g*=1+p);
    print([lift(total)]),
    print([]));
};
