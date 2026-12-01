read("geometry.gp");
read("jets.gp");
run()={
  my(curve=eliminant('z),branch=branchOf(curve),xx=vector(26,i,i-14),vals=apply(a->fibreValue(a,curve,branch),xx));
  my(flex=polinterpolate(xx,vals,'z),content0=content(flex));
  flex/=content0;
  if(pollead(flex)<0,flex=-flex;content0=-content0);
  print("flex primitive polynomial ",flex);
  print("degree and irreducibility ",[poldegree(flex),polisirreducible(flex)]);
  if(poldegree(flex)!=25 || !polisirreducible(flex),error("flex candidate"));
  for(i=13,15,if(fibreValue(i,curve,branch)!=subst(flex,'z,i)*content0,error("holdout interpolation")));
  print("three fresh fibres agree");
  print("PASS")
};
iferr(run(),err,print(err);quit(1));
quit;
