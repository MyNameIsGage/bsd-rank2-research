\\ PARI/GP 2.19.1. Load as a library, then call scan(model,basis,N,start,end).
\\ v_p(log(1+p))=1 for odd p. For a regulator R we report v_p(R)-2
\\ and its first nonzero normalized digit, with absolute valuation bound
\\ on the difference between the exact and reported values.
require(ok,msg)=if(!ok,error(msg));
unitdigit(x,p,v)=lift(Mod(lift(x/p^v),p));
det2(M)=M[1,1]*M[2,2]-M[1,2]*M[2,1];

scan(model,basis,N,lo,hi)={
  my(E=ellinit(model),ap,FG,F,G,d0,d1,d2,err,v,reg,n,digit,method);
  require(ellglobalred(E)[1]==N && E.disc==ellminimalmodel(E).disc,"wrong model");
  require(#basis==2 && prod(j=1,2,ellisoncurve(E,basis[j])),"invalid basis");
  forprime(p=lo,hi,
    ap=ellap(E,p);
    if(N%p==0,print(p,",",ap,",bad,,,");next);
    if(ap%p==0,print(p,",",ap,",supersingular,,,");next);
    if(p==2,print(p,",",ap,",ordinary_two_adic,,,");next);
    method=""; v=0;
    if(p>=5,
      FG=ellpadicheightmatrix(E,p,3,basis); F=FG[1]; G=FG[2];
      d0=det2(F);
      d1=F[1,1]*G[2,2]+F[2,2]*G[1,1]-2*F[1,2]*G[1,2];
      d2=det2(G);
      \\ For integral s2, det(F-s2*G) lies in d0+O(p^err).
      err=min(padicprec(d0,p),min(valuation(d1,p),valuation(d2,p)));
      v=valuation(d0,p);
      if(v<err && v<=2,method="det_bound";digit=unitdigit(d0,p,v);v-=2;err=v+1)
    );
    if(method=="",
      n=if(p==3,5,2);
      while(1,
        reg=ellpadicregulator(E,p,n,basis)/log(1+p+O(p^(n+8)))^2;
        v=valuation(reg,p); err=padicprec(reg,p);
        if(v<err,break); n+=2; require(n<=12,"over 12 digits needed")
      );
      digit=unitdigit(reg,p,v); method=Str("direct_",n); err=v+1
    );
    require(digit>0 && digit<p && err==v+1,"ambiguous leading digit");
    print(p,",",ap,",",method,",",v,",",digit,",",err);
  );
}
