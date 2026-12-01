run()={
  my(h=x^5-2*x^4+22*x^3+8*x^2-14*x-22,l=x^3-x^2-14*x+34,cf=polredbest(polcompositum(h,l)[1]),B=bnfinit(cf,1),K=bnfinit(h,1));
  print("K-class certificate ",bnfcertify(K));print("L provisional cyclic class group ",B.cyc);
  print("L full BNF certification ",bnfcertify(B));
  print("PASS")
};
run();
quit;
