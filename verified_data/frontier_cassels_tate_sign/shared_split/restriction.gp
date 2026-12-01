run()={
  foreach([[1,-1,1,-8109,-279017],[1,-1,0,-672055191,-6705708066275]],co,
    my(E=ellinit(co),f=elldivpol(E,5),m=0,t=0);
    if(poldegree(f)!=12||!polisirreducible(f),error("not a transitive +/- orbit"));
    forprime(p=7,200000,
      if(E.disc%p==0,next);
      if(t==0,my(ap=ellap(E,p),g=polrootsmod('x^2-ap*'x+p,5));if(#g==2,print("distinct F5 eigenvalues possible at ",p," trace ",ap," roots ",Vec(lift(g)));t=p));
      if(p%5==1 && ellap(E,p)%5==3,my(D=ellinit(co,p),rs=polrootsmod(f,p));
        if(#rs==12 && sum(i=1,12,#ellordinate(D,rs[i]))==0,print("Frobenius = -I at ",p," all 12 abscissas fixed, no ordinate fixed");m=p));
      if(t && m,break)
    );
    if(!m||!t,error("missing Frobenius"));if(denominator(E.j)==1,error("j-integrality test inconclusive"));print("j denominator ",denominator(E.j));print("irreducible abscissa polynomial ",f)
  );print("PASS")
};
run();
quit;
