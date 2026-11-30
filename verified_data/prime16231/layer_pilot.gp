\\ Three complete Teichmuller sums at depth three, at actual denominator p^3.
\\ Each contains all p-1 units of the indicated (1+p)-exponent.
\\ Their weighted sum does not determine the full quadratic coefficient.
default(parisizemax, 128000000);
layerpilot() = {
  my(E=ellinit([0,1,1,-2,0]),p=16231,B=p^2,H=p^3,A=Mod(1+p,H));
  my(M,phi,alpha,ai,omega,js=[1,B\2,B-1],a,weights,j,S3,S2,t);
  [M,phi]=msfromell(E,1);
  if(denominator(phi)!=1,error("nonintegral symbol"));
  alpha=select(z->valuation(z,p)==0,polrootspadic('x^2-128*'x+p,p,4))[1];
  ai=1/Mod(lift(alpha),B); weights=Mod(1/2,B)*[ai^3,-ai^4];
  omega=vector(p-1,k,Mod(k,H)^B);
  if(#Set(vector(p-1,k,lift(omega[k])))!=p-1,error("Teichmuller classes"));
  print("PARI ",version()," p^3 = ",H,"; rows = ",B,"; units = ",B*(p-1));
  for(i=1,#js,
    j=js[i]; S3=0; S2=0; t=getwalltime(); my(b=A^j);
    for(k=1,p-1,
      a=lift(omega[k]*b);
      S3+=mseval(M,phi,[oo,a/H]); S2+=mseval(M,phi,[oo,(a%B)/B]);
    );
    print("j=",j," exact symbol sums = ",[S3,S2]," full-period mass mod p^2 = ",
      lift(weights*[S3,S2]~)," elapsed_ms=",getwalltime()-t);
  );
};
iferr(layerpilot(),e,print("FAILED ",e);quit(1));
quit(0)
