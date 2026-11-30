\\ Local arithmetic inputs only. No analytic symbols or determinant generators.
check_local(ok, message) = if(!ok, error(message));
run_local() = {
  my(E=ellinit([0,0,0,-456382227,-3752677112114]), bad=[2,3,5,7,11]);
  my(expected_a=[0,0,1,0,-1], expected_tamagawa=[1,2,1,2,1]);
  check_local(ellglobalred(E)[1]==194040, "conductor");
  for(i=1,#bad,
    my(l=bad[i], local=elllocalred(E,l), a=ellap(E,l));
    check_local(a==expected_a[i] && local[4]==expected_tamagawa[i], "local input");
    print("ell=",l," trace=",a," Kodaira_code=",local[2],
          " Tamagawa=",local[4]," v_min_disc=",valuation(E.disc,l),
          " v_j=",valuation(E.j,l)," nonsingular_order=",l-a);
  );
  check_local(valuation(E.disc,11)==1 && valuation(E.j,7)==-2, "Tate reduction");
  my(a41=ellap(E,41), discriminant=a41^2-4*41);
  forprime(q=5,7,
    for(i=1,#bad,
      my(l=bad[i]);
      if(l!=q,check_local((l-expected_a[i])*expected_tamagawa[i]%q,
                          "away bad-place q-torsion"));
    );
    check_local(kronecker(discriminant,q)==-1, "irreducible Frobenius");
    print("q=",q," a_41=",a41," disc_41=",discriminant,
          " Legendre=",kronecker(discriminant,q));
  );
};
iferr(run_local(),e,print("ERROR ",e);quit(1));
quit(0)
