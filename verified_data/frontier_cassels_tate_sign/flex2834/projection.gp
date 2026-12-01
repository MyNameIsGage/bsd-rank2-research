read("geometry.gp");
run()={
  my(q=eliminant('z));
  print("curve plane equation ",q);
  print("leading coeff ",pollead(q,'y));
  print("discriminant factors ",factor(poldisc(q,'y)));
  print("PASS")
};
iferr(run(),err,print(err);quit(1));
quit;
