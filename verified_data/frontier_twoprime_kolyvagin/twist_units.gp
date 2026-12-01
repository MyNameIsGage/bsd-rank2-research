\\ Independent cyclotomic Selmer bound for the -7 twist via level-389 symbols.
\\ Parameter coefficient is set by the bounded Python runner.
E = ellinit([0,1,1,-2,0]);
F = ellinit([0,-7,7,-98,-98]);
N = 19061;
twistSymbol(x) = sum(j=1,6,kronecker(-7,j)*mseval(M,S,[oo,x+j/7]));
fourierCheck(n,a,an,decay) = {
  my(b=lift(-1/Mod(N*a,n)), z=exp(2*Pi*I/n));
  my(weights=vector(n),h=decay);
  for(k=1,#an,weights[1+k%n]+=an[k]/k*h;h*=decay);
  real(sum(j=0,n-1,weights[1+j]*(z^(j*a%n)-z^(j*b%n))))/F.omega[1]
};
run()={
  my(q=coefficient,seen=0,found=0);
  [M,S]=msfromell(E,-1);
  if(ellglobalred(F)[1]!=N || ellrootno(F)!=-1 || twistSymbol(0)!=0,error("twist or base symbol"));
  print("models ",[E.disc,F.disc,N,ellglobalred(F)[3],ellap(E,q),ellap(F,q),ellrank(F)[1..2]]);
  if(abs(F.omega[1]*sqrt(7)/(-imag(E.omega[2]))-1)>1e-22,error("period ratio"));
  forprime(n=3,60000,
    if(N%n==0 || n%q!=1 || (ellap(F,n)-2)%q, next);
    my(C=ellinit(F[1..5],n),cyc=ellgroup(C));
    if(#cyc==2 && cyc[2]%q==0,next);
    seen++;
    my(g=znprimroot(n), powers=vector(n-1),curr=Mod(1,n));
    for(k=0,n-2,powers[lift(curr)]=k%q;curr*=g);
    my(bins=vector(q),sample=vector(min(5,(n-1)/2)),v);
    for(a=1,(n-1)/2,
      v=twistSymbol(a/n);
      if(v!=twistSymbol(-a/n),error("even symbol"));
      bins[1+powers[a]]+=v;
      if(a<=#sample,sample[a]=v)
    );
    if(vecsum(bins)!=0,error("Hecke marginal"));
    my(delta=sum(j=1,q,(j-1)*bins[j]),digit=lift(Mod(delta,q)));
    print("support ",[q,n,ellap(F,n),cyc,lift(g),bins,delta,digit,sample]);
    my(h=2*Pi/(n*sqrt(N)),an=ellan(F,ceil(45/h)));
    for(a=1,#sample,
      my(err=abs(sample[a]-fourierCheck(n,a,an,exp(-h))));
      if(err>1e-11,error("independent cusp mismatch ",[a,sample[a],err]))
    );
    print("cusp_controls ",[#sample,#an]);
    if(digit,found=1;break);
    if(seen>=5,break)
  );
  print("unit_found ",found)
};
iferr(run(),e,print(e);quit(1));
quit(0);
