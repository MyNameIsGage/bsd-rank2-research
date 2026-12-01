\\ Additional split primes for out-of-sample signed localizations.
split(F,p0) = {
  my(n=0);
  forprime(p=p0+1,65000,
    if(p%5!=1 || F.disc%p==0 || (p+1-ellap(F,p))%25,next);
    my(cyc=ellinit(F[1..5],p).cyc);
    if(#cyc==2 && cyc[2]%5==0,print(p);n++;if(n==2,break)));
  if(n!=2,error("too few split places"));
};
iferr(print("2834");split(ellinit([1,0,0,-607,5721]),4931);print("196794");split(ellinit([1,-1,0,234,256]),6451);print("PASS"),err,print(err);quit(1));quit;
