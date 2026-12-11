\\ RC-5 extension (beyond the four requested): the next four rank-3 curves on the LMFDB conductor-sorted list,
\\ 16811a1, 18097b1, 18562c1, 18745a1 (all squarefree level; 20888a1 is skipped as non-squarefree). Verify model, conductor, rank, torsion, Tamagawa, CM, isogeny class, MW basis.
default(parisize, "1G"); default(parisizemax, "4G");
CURVES = [["16811a1", [0,0,1,-1,6]], ["18097b1", [1,1,1,-10,6]], ["18562c1", [1,0,1,-20,30]], ["18745a1", [0,1,1,-146,636]]];
{foreach(CURVES, c, my(E = ellinit(c[2]), N = ellglobalred(E), Em = ellminimalmodel(E), an = ellanalyticrank(E), rk, B, Bs, tam);
  print("=== ", c[1], "  ", c[2]);
  print("  minimal model: ", Em[1..5] == E[1..5], "   conductor N = ", N[1], " = ", factor(N[1]), "   squarefree: ", issquarefree(N[1]),
        "   Delta = ", factor(E.disc));
  tam = N[3]; print("  Tamagawa product = ", tam, "   local data [p, kodaira, c_p]: ", vector(#N[4][,1], i, my(p = factor(N[1])[i,1], lr = elllocalred(E, p)); [p, lr[2], lr[4]]));
  print("  torsion = ", elltors(E)[1], "   j = ", E.j, "   CM: ", iferr(elliscm(E), er, if(denominator(E.j) == 1, "j integral: check", 0)),
        "   isogeny class size = ", #ellisomat(E)[1]);
  print("  analytic rank = ", an[1], "   L^(r)(1) (ellanalyticrank) = ", an[2]);
  rk = ellrank(E); print("  ellrank: [lower, upper] = ", rk[1..2], "   points: ", rk[4]);
  B = ellsaturation(E, rk[4], 1000);
  print("  saturated basis (<1000) = ", B, "   real regulator = ", matdet(ellheightmatrix(E, B)));
  my(Om = E.omega[1] * if(E.disc > 0, 2, 1));
  print("  #Sha_an = L^(3)(1)/3! * tors^2 / (Omega_E Reg Tam) = ", an[2] / 6 * elltors(E)[1]^2 / (Om * matdet(ellheightmatrix(E, B)) * tam)));}
quit;
