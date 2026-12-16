\\ Locate finite-precision errors against exact division-polynomial tests.
auditdepth(p,a,prec,x0)={
  my(m=p+1-a,E=ellinit([0,1,1,-2,0]*(1+O(p^prec))),W=ellmul(E,[x0+O(p^prec),O(p^prec)],m));
  if(#W==1,return([999,0,0]));
  my(t=-W[1]/W[2]);
  [valuation(t,p),padicprec(t,p),lift(t/p+O(p))]
};
comparedepth(low,high)={
  my(E=ellinit([0,1,1,-2,0]),tr=ellan(E,high),p3=List(),p12=List(),extra=List());
  forprime(p=low,high,
    my(a=tr[p]);
    if(p==389 || a==0 || (a-1)%p==0,next);
    for(i=0,1,
      my(lo=auditdepth(p,a,3,i),hi=auditdepth(p,a,12,i));
      if(hi[2]<2,error("need more precision"));
      if(lo[1]>=2,listput(p3,[p,i]));
      if(hi[1]>=2,listput(p12,[p,i]));
      if(lo[1]>=2 || hi[1]>=2,listput(extra,[p,i,a,lo,hi,auditdepth(p,a,18,i)]))));
  print("three ",Vec(p3));print("twelve ",Vec(p12));print("diagnostics ",Vec(extra));
};
