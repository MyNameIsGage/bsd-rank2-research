run()={
  my(Es=[[1,-1,1,-8109,-279017],[1,-1,0,-672055191,-6705708066275]],fs=[[-4,4,-8,-4,0,1],[-22,-14,8,22,-2,1],[-2808,777,87,-40,-1,1],[6912,-1632,-132,46,-1,1]]);
  for(t=1,2,
    my(E=ellinit(Es[t]),f=elldivpol(E,2),f3=4*x^3+E.b2*x^2+2*E.b4*x+E.b6);
    print("target ",[2834,196794][t]," 2-torsion cubic ",factor(f3)," ; reduced ",polredabs(f3)," disc ",nfdisc(f3));
    for(j=2*t-1,2*t,
      my(h=Polrev(fs[j]),com=polcompositum(h,polredabs(f3)));
      if(#com!=1||poldegree(com[1])!=15,error("unexpected splitting of cubic"));
      print("quintic ",h," 2-descent cubic absolute degree ",poldegree(com[1])," signature ",nfinit(h).sign);
      print("degree-15 discriminant ",nfdisc(com[1]));print("reduced absolute polynomial ",polredbest(com[1]))
    )
  );print("PASS")
};
run();
quit;
