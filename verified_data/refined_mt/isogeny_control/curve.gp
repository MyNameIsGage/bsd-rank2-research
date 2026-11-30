\\ Use together with ../389/scan.gp for direct Kummer evaluations on F.
control(rows)={
  my(E=ellinit([0,0,0,-456382227,-3752677112114]), target=[0,0,0,-28524027,-58634984954]);
  my(F=ellinit(target),src=[[255990,129052966],[618065/16,385385049/64]],tors=[-12334,0]);
  my(basis=[[-4234657/1369,-19015920/50653],[-5711545/1849,-68457312/79507]]);
  my(classes,degrees,model,isog,dual,v,idx=0);
  [classes,degrees]=ellisomat(E);
  for(i=1,#classes,if(degrees[1,i]==2 && ellminimalmodel(ellinit(classes[i][1]))[1..5]==target,idx=i));
  check(idx!=0,"missing degree-two neighbor");
  [model,isog,dual]=classes[idx];
  check(ellminimalmodel(ellinit(model),&v)[1..5]==target && v==[2,0,0,0],"minimal model");
  check(isog[3]==x+12334 && ellisoncurve(E,tors) && ellmul(E,tors,2)==[0],"kernel");
  \\ Quotient x-coordinate is f/h² and y-coordinate g/h³; minimalization
  \\ then divides x by 4 and y by 8, giving pullback equal to 2 omega_E.
  check(deriv(isog[1]/isog[3]^2,'x)*y/(isog[2]/isog[3]^3)==1,"normalized differential");
  check(E.disc>0 && F.disc>0 && E.a6<0 && tors[1]<0,"kernel off unbounded real component");
  my(free_images=vector(2),dual_images=vector(2));
  for(i=1,2,
    free_images[i]=ellchangepoint(ellisogenyapply(isog,src[i]),v);
    check(ellisoncurve(F,basis[i]) && ellmul(F,basis[i],2)==free_images[i],"halves");
    dual_images[i]=ellisogenyapply(dual,ellchangepointinv(basis[i],v));
    check(ellmul(E,ellsub(E,src[i],dual_images[i]),2)==[0],"dual images mod torsion")
  );
  my(red=ellglobalred(F), T=elltors(F), src_red=ellglobalred(E));
  check(red[1]==194040 && red[3]==128 && T[1]==4 && src_red[3]==4 && elltors(E)[1]==2,"invariants");
  \\ The rational numbers in these fields use exact GP syntax (no decimal rounding).
  print("{\"gp\":",version(),",\"target\":",target,",\"degree\":2,\"target_discriminant\":",F.disc,
        ",\"tamagawa_primes\":",Vec(red[4][,1]),",\"tamagawa_numbers\":",apply(v->v[4],red[5]),
        ",\"target_torsion_structure\":",T[2],",\"target_torsion_generators\":",T[3],
        ",\"minimal_change\":",v,",\"kernel\":",tors,",\"source_basis_gp\":\"",src,"\",",
        "\"target_basis_gp\":\"",basis,"\",\"isogeny_images_gp\":\"",free_images,
        "\",\"dual_images_gp\":\"",dual_images,"\"}");
  for(i=1,#rows,
    my(q=rows[i][1],r=rows[i][2],g=rows[i][3],Er=ellinit(target,r),G=ellgroup(Er));
    check(isprime(r) && (r-1)%q^2==0 && #G==2 && G[2]%q==0,"eligible");
    my(K=kummer(Er,q,r,Mod(g,r),basis));
    print("{\"q\":",q,",\"r\":",r,",\"g\":",g,",\"group\":",G,",\"T\":",K[1],",\"U\":",K[2],
          ",\"columns\":",K[3],",\"w\":",K[4],"}")
  )
};
