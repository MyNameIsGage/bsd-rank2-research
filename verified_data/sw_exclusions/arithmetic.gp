\\ Exact local checks for the leading-term bound, independent of the analytic sums.
need(ok,msg)=if(!ok,error(msg));

localdata(model,basis,N,p)={
  my(E=ellinit(model),gr=ellglobalred(E),rk=ellrank(E,0,basis),tor=elltors(E)[1]);
  my(nreal=if(E.disc>0,2,1),ap=ellap(E,p),fac=factor(N)[,1],inert=[],frob=[]);
  need(p>=5 && isprime(p) && N%p && ap%p,"bad or nonordinary target");
  need(gr[1]==N && E.disc==ellminimalmodel(E).disc,"nonminimal curve or wrong conductor");
  need(rk[1..2]==[2,2] && tor==1,"rank or torsion");
  for(j=1,#fac,
    my(l=fac[j],v=valuation(E.disc,l),red=elllocalred(E,l));
    if(red[2]>4 && v%p,inert=[l,v,red[2]];break)
  );
  forprime(l=2,2000,
    if(l==p || N%l==0,next);
    my(a=ellap(E,l),d=a^2-4*l);
    if(kronecker(d,p)==-1,frob=[l,a,d];break)
  );
  need(#inert && #frob,"missing full-image witness");
  my(z=select(u->valuation(u,p)==0,polrootspadic('x^2-ap*'x+p,p,7))[1]);
  my(eps=(1-1/z)^2,ve=valuation(eps,p),vt=valuation(gr[3],p));
  need(ve<padicprec(eps,p),"unresolved Euler multiplier");
  [version(),E.disc,nreal,rk[1..2],tor,gr[3],ap,lift(Mod(lift(z),p^3)),ve,vt,
   lift(Mod(lift(eps/p^ve),p)),inert,frob];
};

\\ Model-specific straight integration at all p^(k+1) unit cylinders.
\\ No Hecke rows, parent-disc pairing or expected regulator digit occur here.
uncompressed(model,p,k)={
  my(E=ellinit(model),M,phi,ap=ellap(E,p),q=p^k,h=p*q);
  my(comp=if(E.disc>0,2,1),u=select(z->valuation(z,p)==0,
     polrootspadic('x^2-ap*'x+p,p,k+2))[1]);
  my(iu=1/Mod(lift(u),q),mult=iu^(k+1)/comp,d=Mod(1,h),g=1+p);
  my(omega=vector(p-1,i,lift(Mod(i,h)^q)),weights=vector(3,i,Mod(0,q)));
  my(cache,visited=0);
  [M,phi]=msfromell(E,1);
  cache=vector(q,a,if(a%p,mseval(M,phi,[oo,a/q]),0));
  for(j=0,q-1,
    my(mass=0);
    for(i=1,#omega,
      my(a=lift(d*omega[i]));
      mass+=mseval(M,phi,[oo,a/h])-iu*cache[a%q];
      visited++
    );
    mass*=mult;
    weights+=mass*[1,j,binomial(j,2)];
    d*=g
  );
  need(visited==q*(p-1) && d==1 && znorder(Mod(g,h))==q,"unit enumeration");
  [h,visited,lift(weights)];
};
