selection()={
  my(E=ellinit([0,1,1,-2,0]),count=0);
  print("named ",apply(isprime,[48871,48883,48889]));
  forprime(q=48870,49000,my(a=ellap(E,q));print("tested ",[q,a]);
    if(q==389 || a%q==0,next); count++;
    if(count==3,return()));
  error("too few ordinary primes");
};
iferr(selection(),e,print(e);quit(1));quit
