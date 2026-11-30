\\ Writes one JSON object on standard output. No p-adic L-function is called.
export_table() = {
  my(p=389, coeff=[0,1,1,-2,0], E=ellinit(coeff), M, s, v, den);
  [M,s] = msfromell(E,1);
  v = vector(p+1);
  for(t=0,p-1, v[t+1]=mseval(M,s,[0,if(t==0,oo,-1/t)]));
  v[p+1] = mseval(M,s,[oo,0]);
  den = denominator(v);
  print("{\"pari_version\":",version(),",\"model\":", coeff,",\"level\":",ellglobalred(E)[1],",\"discriminant\":",E.disc,",\"plus_component_period\":true,\"common_denominator\":",den,",\"numerators\":",den*v,"}");
};
iferr(export_table(), e, print("ERROR: ", e); quit(2));
quit
