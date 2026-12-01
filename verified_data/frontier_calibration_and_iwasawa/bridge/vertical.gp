\\ Compute the binomial moments by directly integrating all stabilized unit disks.
moments(M,S,p,a,alpha,c,depth)={
  my(h=p^(depth-1), m=p*h, w=Mod(lift(znprimroot(m)),m)^h, principal=Mod(1+p,m));
  my(small=vector(h,i,if(i%p,mseval(M,S,[oo,i/h]),0)));
  my(acc=vector(7),count=0,y=Mod(1,m));
  for(j=0,h-1,
    my(u=y,bin=0);
    for(k=0,(p-1)/2-1,
      my(t=lift(u));bin+=2*(mseval(M,S,[oo,t/m])-small[(t%h)]/alpha);
      u*=w;count+=2
    );
    for(k=0,6,acc[k+1]+=binomial(j,k)*bin);
    y*=principal
  );
  if(count!=eulerphi(m),error("incomplete unit sweep"));
  \\ For k<p, binom(j,k) is integral and constant on a disk modulo h.
  [count,vector(min(p,7),k,lift(Mod(acc[k]/(c*alpha^depth),h)))]
};
vertical(E,B,p,lastdepth=3,digits=3)={
  my(M,S);[M,S]=msfromell(E,1);
  my(a=ellap(E,p),c=if(E.disc>0,2,1),roots=polrootspadic(x^2-a*x+p,p,9));
  my(alpha=select(t->valuation(t,p)==0,roots)[1],xalpha=lift(Mod(truncate(alpha),p^6)));
  my(eps=(1-1/alpha)^2, heights=List());
  for(i=digits+4,digits+5,my(R=ellpadicregulator(E,p,i,B)/log(1+p+O(p^(i+3)))^2);
    if(padicprec(R,p)<digits,error("inadequate regulator precision"));
    listput(heights,[valuation(R,p),lift(Mod(truncate(R),p^digits))]));
  print("height ",Vec(heights));print("ordinary ",[a,xalpha,lift(Mod(truncate(eps),p^3))]);
  for(d=2,lastdepth,
    my(out=moments(M,S,p,a,xalpha,c,d));
    print(Str("depth",d), " ",out)
  )
};
