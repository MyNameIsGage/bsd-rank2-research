\\ Run with gp -fq verified_data/adjoint_test/verify_division.gp.
\\ Direct arithmetic Frobenius on a q-division point of P or Q on 389a1.
\\ Coordinates use the ordered torsion bases in verify_local.py. This
\\ calculation uses neither its pairing functions nor its Frobenius matrices.

check_division(E, q, r, basis, R, expected) = {
  my(xmap=ellxn(E,q,'x));
  \\ If [q]H=R, its x-coordinate solves numerator - x(R)*denominator = 0.
  my(factors=factor(xmap[1]-R[1]*xmap[2]), factor_x=factors[1,1]);
  my(degree=poldegree(factor_x));
  if(degree!=q, error("unexpected division-field degree at ",[q,r,R],": ",degree));
  my(s=ffgen(factor_x,'s), over_field=ellinit([0,1,1,-2,0],s));
  my(lifts=select(H->ellmul(over_field,H,q)==R,
                  apply(y->[s,y],ellordinate(over_field,s))));
  if(#lifts!=1, error("x-coordinate did not determine a unique lift of ",R));
  my(H=lifts[1], FH=[H[1]^r,H[2]^r]);
  my(V=ellsub(over_field,FH,H));
  if(ellmul(over_field,V,q)!=[0], error("Frobenius difference is not q-torsion"));

  \\ At a split prime, changing H by any element of E[q] leaves V fixed.
  my(coordinates=List());
  for(i=0,q-1,
    for(j=0,q-1,
      if(elladd(over_field,ellmul(over_field,basis[1],i),
                           ellmul(over_field,basis[2],j))==V,
         listput(coordinates,[i,j]))
    )
  );
  if(#coordinates!=1 || coordinates[1]!=expected,
     error("Frobenius coordinate mismatch at ",[q,r,R],": ",Vec(coordinates),
           " expected ",expected));
  print("q=",q," r=",r," R=",R," degree=",degree," (F-1)H=",coordinates[1])
};

run() = {
  my(rows=[
    [7,281,[[189,21],[241,198]],[[4,0],[1,5]]],
    [11,258919,[[253048,201853],[44898,171146]],[[4,1],[7,6]]],
    [13,203659,[[174549,93054],[142681,125547]],[[5,1],[2,5]]]
  ]);
  print("PARI ",version());
  for(i=1,#rows,
    my(q=rows[i][1],r=rows[i][2],basis=rows[i][3],expected=rows[i][4]);
    my(E=ellinit([0,1,1,-2,0],r));
    if(!isprime(q) || !isprime(r) || E.disc==0 || (r-1)%q,
       error("invalid split-prime input"));
    if(!ellisoncurve(E,basis[1]) || !ellisoncurve(E,basis[2])
       || ellmul(E,basis[1],q)!=[0] || ellmul(E,basis[2],q)!=[0]
       || sum(j=0,q-1,ellmul(E,basis[1],j)==basis[2]),
       error("invalid rational q-torsion basis"));
    check_division(E,q,r,basis,[0,0],expected[1]);
    check_division(E,q,r,basis,[1,0],expected[2])
  )
};
iferr(run(),e,print("ERROR ",e);quit(1));
quit(0)
