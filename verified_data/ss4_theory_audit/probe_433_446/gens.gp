default(parisizemax, 2000000000);
{foreach([["389a1",[0,1,1,-2,0]],["433a1",[1,0,0,0,1]],["446d1",[1,-1,0,-4,4]]], C,
  my(E = ellinit(C[2]), r = ellrank(E), P = ellsaturation(E, r[4], 1000), M, reg);
  M = matrix(#P, #P, i, j, ellheight(E, P[i], P[j])); reg = matdet(M);
  print(C[1], " ellrank=", r[1..3], " gens=", P, " oncurve=", vector(#P, i, ellisoncurve(E, P[i])),
        " Reg=", reg, " ellbsd*Reg/(L''(1)/2)=", ellbsd(E)*reg/(lfun(E,1,2)/2)));
}
quit
