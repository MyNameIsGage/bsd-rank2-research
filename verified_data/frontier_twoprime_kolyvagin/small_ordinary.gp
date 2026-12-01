E=ellinit([0,1,1,-2,0]);
run()={
  my(q=coefficient);
  print("base ",[q,ellap(E,q),ellpadiclambdamu(E,q)]);
  if(q==5,print("twist ",[-7,q,ellpadiclambdamu(E,q,-7)]))
};
iferr(run(),e,print(e);quit(1));
quit(0);
