\\ PARI/GP 2.19.1. Run from this directory with gp -fq descent.gp.
ck(b,msg)=if(!b,error(msg));
main()={
  my(E=ellinit([0,0,0,-456382227,-3752677112114]),rad=110);
  my(P=[255990,129052966],Q=[618065/16,385385049/64],T=[-12334,0]);
  my(forms,descent,expected=[1764,1155,-462,5292,2310],m=[-2310,-2,5,-770,-1]);
  setrand(1);
  ck(E.disc==4260366878423040 && ellglobalred(E)[1]==194040,"curve invariants");
  ck(x^3+E.a4*x+E.a6==(x+12334)*(x^2-12334*x-304254671),"2-division cubic");
  ck(12334^2+4*304254671==3528^2*rad,"division field");
  ck(elltors(E)==[2,[2],[T]],"rational torsion");
  ck(ellisoncurve(E,P)&&ellisoncurve(E,Q),"supplied points");
  descent=ellrank(E,0,[P,Q]); ck(descent[1..3]==[2,2,2],"2-descent and rank");
  print("PARI ",version()," rank and pairing = ",descent);
  print("minimal model = ",E[1..5]," disc = ",E.disc," conductor = ",ellglobalred(E)[1]);
  print("torsion = ",elltors(E),"; division field = Q(sqrt(110))");
  forms=ell2cover(E); ck(#forms==5,"Selmer dimension");
  for(i=1,#forms,
    my(f=forms[i][1],M=forms[i][2],a=polcoef(f,4),u=-9240/a,v=-9261/a);
    ck(a==expected[i],"basis order");
    ck(f==a*(x^2-u)*(x^2-v),"branch radicands");
    ck(issquare(u/m[i])&&issquare(v/(110*m[i])),"branch squareclasses");
    ck(M[1]*y^2+12334*f==441*x^2,"common Kummer component");
    ck(ellisoncurve(E,Mod(M,y^2-f)),"cover equation and map");
    print("basis ",i," quartic and map = ",forms[i],", branch classes = ",[m[i],110*m[i]]);
  );
  print("PASS");
};
iferr(main(),err,print(err);quit(1));
quit(0);
