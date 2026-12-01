read("payload.gp");
run()={
  my(F=ellinit([1,0,0,-607,5721]),psi=elldivpol(F,5),q=payload(),f=q[1],found=0);
  forprime(p=11,2000000,
    if(F.disc%p==0||p%5!=1||ellap(F,p)%5!=2,next);
    if(#polrootsmod(psi,p)!=12,next);
    if(#polrootsmod(f,p)==25,print("completely split prime ",p);found=1;break)
  );
  if(!found,error("split fibre not found"));
  print("PASS")
};
iferr(run(),err,print(err);quit(1));
quit;
