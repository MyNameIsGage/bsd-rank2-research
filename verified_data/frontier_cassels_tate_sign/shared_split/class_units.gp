run()={
  my(h=x^5-4*x^3-8*x^2+4*x-4,l=x^3-x^2-14*x+34,cf=polredbest(polcompositum(h,l)[1]),B=bnfinit(cf,1));
  print("Bnf group (requires certification) ",B.cyc," units ",#B.fu," signature ",B.sign," torsion ",B.tu[1]);
  print("total bnf seconds ",gettime()/1000);
  print("PASS")
};
run();
quit;
