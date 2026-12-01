selectprime()={
  my(E=ellinit([0,1,1,-2,0]),P=[[0,0],[1,0]]);
  forprime(q=48860,64999,
    my(a=ellap(E,q));if(a%q==0 || a%q==1,print("skip ",[q,a]);next);
    my(L=log(1+q+O(q^8)),r=ellpadicregulator(E,q,4,P)/L^2);
    if(padicprec(r,q)<2,error("height precision too small"));
    print("candidate ",[q,a,padicprec(r,q),valuation(r,q),lift(Mod(lift(r),q^2))]);
    if(valuation(r,q)==0,print("chosen ",q);return())
  );error("no qualifying prime")
};
iferr(selectprime(),e,print(e);quit(1));quit
