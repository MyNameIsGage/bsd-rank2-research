/* Named benchmark table: Direction-1 invariants + ellrank + #ell2cover (= dim_F2 Sel_2, PARI doc: basis of
   everywhere locally soluble 2-covers). Modular degree only where N <= 2*10^5. */
C=[["389a1",[0,1,1,-2,0]],["433a1",[1,0,0,0,1]],["571b1",[0,1,1,-4,2]],["1141a1",[1,0,0,-27,94]],["2834d1",[1,-1,1,-8109,-279017]],["196794cd1",[1,-1,0,-672055191,-6705708066275]],["194040.cu1",[0,0,0,-456382227,-3752677112114]],["53295337.a1",[1,-1,0,94,9]]];
{for(i=1,#C, my(a=C[i][2],E=ellinit(a),N=ellglobalred(E)[1],t=getabstime(),f,rk,s2);
  f=iferr(feat(a,N<=2*10^5),e,iferr(feat(a,0),e2,"err"));
  rk=iferr(ellrank(E)[1..3],e,"err"); s2=iferr(#ell2cover(E),e,"err");
  write("bench_table.txt",Str(C[i][1],";",f,";",rk,";",s2,";",elltors(E)[2],";",getabstime()-t,"ms")))}
