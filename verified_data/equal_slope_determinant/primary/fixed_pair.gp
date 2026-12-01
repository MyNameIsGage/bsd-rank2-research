\\ Uses datum() from extended.gp, supplied by fixed_pair.py.
fixed(q,l,t) = {
  my(E=ellinit([0,1,1,-2,0]),M,S,els=[l,t],row);
  print("version ",version());
  if(!isprime(q) || q<=2 || l==t,error("invalid input"));
  for(i=1,2,
    my(s=els[i]);
    if(!isprime(s) || s==389 || s%q!=1,error("ineligible auxiliary prime"));
    my(d=s+1-ellap(E,s));
    row=datum(E,q,s,valuation(d,q)>1);
    if(!#row,error("cyclic nonzero localization required"));
    print("local ",row)
  );
  [M,S]=msfromell(E,1);
  my(V=vector(390));
  for(i=0,388,V[i+1]=mseval(M,S,[0,if(i==0,oo,-1/i)]));
  V[390]=mseval(M,S,[oo,0]);
  if(denominator(V)!=1,error("nonintegral table"));
  print("table ",V);
  print("done")
};
iferr(fixed(eval(getenv("PROBE_Q")),eval(getenv("PROBE_L")),eval(getenv("PROBE_T"))),e,print("failed ",e);quit(1));
quit(0)
