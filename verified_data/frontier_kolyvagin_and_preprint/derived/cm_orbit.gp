/* Independent construction of the conjugates. Enumerate the N-system and index
   its reduced quadratic forms by powers of the first primitive group element.
   The centred derivative is periodic mod q. Fit its q conjugates once, using
   the real polynomial forced by reflection, rather than squaring its orbit. */
E = ellinit([0,1,1,-2,0]); N=389;
run_cm(ell,q,digits) =
{
  localprec(digits+35);
  my(disc=-7*ell^2,h=qfbclassno(disc),beta,seen=Map(),forms=List());
  for(b=0,2*N-1,if((b^2+7)%(4*N)==0,beta=ell*b;break));
  for(m=1,200,
    my(a=m*N,bstart=-a+((beta+a)%(2*N)));
    forstep(b=bstart,a,2*N,if((b^2-disc)%(4*a),next);
      my(c=(b^2-disc)/(4*a));
      if(gcd([a,b,c])>1,next);
      my(k=Str(Vec(qfbred(Qfb(a,b,c)))));
      if(!mapisdefined(seen,k),mapput(seen,k,[a,b,c])));
    if(#seen==h,break));
  if(#seen!=h || h!=ell+1,error("class set"));
  my(keys=Vec(seen),g=0,identity=qfbred(qfbpow(Qfb(Vec(mapget(seen,keys[1]))),0)));
  for(j=1,#keys,
    my(t=qfbred(Qfb(Vec(mapget(seen,keys[j])))));
    if(vecmin([qfbred(qfbpow(t,h/s))!=identity |s<-factor(h)[,1]]),g=t;break));
  if(!g,error("primitive form"));
  my(orbit=vector(h,j,mapget(seen,Str(Vec(qfbred(qfbpow(g,j-1)))))),z=vector(h),limits=vector(h),ratio=vector(h));
  for(j=1,h,
    my(a=orbit[j][1],b=orbit[j][2]);
    ratio[j]=exp(Pi*I*(-b+sqrt(disc))/a);
    limits[j]=ceil(((digits+14)*log(10)-log(1-abs(ratio[j])))/(-log(abs(ratio[j])))));
  my(an=ellan(E,vecmax(limits)));
  for(j=1,h,
    my(s=0.,u=ratio[j]);
    forstep(i=limits[j],1,-1,s=(s+an[i]/i)*u);
    z[j]=s);
  my(weights=vector(h,i,centerlift(Mod(i-1,q))));
  my(xs=vector(q,j,ellztopoint(E,sum(i=1,h,weights[i]*z[1+((i+j-2)%h)]))[1]));
  my(f=prod(j=1,q,x-xs[j]));
  my(bnd=10^(digits\2-8),poly=Pol([bestappr(real(t),bnd)|t<-Vec(f)]));
  my(prim=poly/content(poly),err=exponent(f-poly));
  if(poldegree(prim)!=q || !polisirreducible(prim) || err> -3*(digits-10),error("orbit reconstruction failed"));
  print("ell=",ell," q=",q," digits=",digits," max_terms=",vecmax(limits)," coefficient agreement < 2^",err+1);
  print("polynomial=",prim);
}
run_cm(ell,q,places);
