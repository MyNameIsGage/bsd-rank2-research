read("cyclic_core.gp");
otherPrime()={
  my(F=ellinit([1,0,0,-607,5721]),psi=elldivpol(F,5),f=payload()[1]);
  forprime(p=246643,3000000,
    if(F.disc%p==0||p%5!=1||ellap(F,p)%5!=2,next);
    if(#polrootsmod(psi,p)==12&&#polrootsmod(f,p)==25,return(p))
  );
  error("further split prime not found")
};
cyclic(otherPrime(),1);
quit;
