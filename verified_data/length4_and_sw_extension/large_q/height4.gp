height(q)={
  my(E=ellinit([0,1,1,-2,0]),P=[[0,0],[1,0]], gam=log(1+q+O(q^9)),r=ellpadicregulator(E,q,4,P)/gam^2);
  if(padicprec(r,q)<2,error("insufficient height precision"));
  print("height ",[q,ellap(E,q),padicprec(r,q),valuation(r,q),lift(Mod(lift(r),q^2))]);
};
iferr(height(eval(getenv("AUDIT_PRIME"))),e,print(e);quit(1));quit
