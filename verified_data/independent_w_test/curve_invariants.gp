\\ Invariants of candidate curves for the pre-registered test (no h_r computed here).
\\ Serre's surjectivity criterion (Serre 1972, Prop. 19 / standard form): for q >= 5 the
\\ mod-q image is GL_2(F_q) if Frobenius images include (i) a^2-4p a nonzero nonsquare with a != 0,
\\ (ii) a^2-4p a nonzero square with a != 0, (iii) u = a^2/p not in {0,1,2,4} and
\\ u^2-3u+1 != 0 mod q; together with surjective determinant (automatic).
serre(E, q, B) = { my(f1=0,f2=0,f3=0, a, D, u);
  forprime(p = 2, B, if(ellglobalred(E)[1] % p == 0 || p == q, next);
    a = ellap(E, p); D = Mod(a^2 - 4*p, q);
    if(D != 0 && !issquare(D) && a % q, f1 = p);
    if(D != 0 && issquare(D) && a % q, f2 = p);
    u = Mod(a^2, q)/p;
    if(u != 0 && u != 1 && u != 2 && u != 4 && u^2 - 3*u + 1 != 0, f3 = p);
    if(f1 && f2 && f3, return([f1, f2, f3])));
  0; }

info(ainv) = { my(E = ellinit(ainv), gr = ellglobalred(E), N = gr[1], rk, G, Gs, ar, L2, reg, om, sha, iso, tors);
  rk = ellrank(E);
  G = rk[4];
  Gs = ellsaturation(E, G, 1000);
  \\ reduce to a basis of the free part via LLL on height pairing
  my(M = ellheightmatrix(E, Gs), U = qflllgram(M));
  Gs = vector(#U, i, my(Pt = [0]); for(j = 1, #Gs, Pt = elladd(E, Pt, ellmul(E, Gs[j], U[j, i]))); Pt);
  reg = matdet(ellheightmatrix(E, Gs));
  ar = ellanalyticrank(E);
  L2 = ar[2] / factorial(ar[1]);
  tors = elltors(E)[1];
  om = E.omega[1] * if(E.disc > 0, 2, 1);
  sha = L2 * tors^2 / (om * reg * gr[3]);
  iso = ellisomat(E);
  print("model ", ainv, "  N=", N, " = ", factor(N));
  print("  disc ", E.disc, "  c_inf ", if(E.disc > 0, 2, 1), "  Tamagawa ", gr[3], " local ", [ [v[1], v[4]] | v <- gr[5] ]);
  print("  kodaira/reduction ", [ [v[1], v[2], v[3]] | v <- gr[5] ], " ap at bad: ", [ [p, ellap(E, p)] | p <- factor(N)[,1]~ ]);
  print("  torsion ", tors, "  ellrank ", rk[1..2], "  analytic rank ", ar[1]);
  print("  generators (saturated, LLL) ", Gs);
  print("  regulator ", reg, "  L^(r)(1)/r! ", L2, "  Omega_full ", om, "  Omega_0 ", E.omega[1]);
  print("  Sha_an ", sha);
  print("  isogeny class size ", #iso[1], "  manin const (ellmaninconstant) ", iferr(ellmaninconstant(E), e, "n/a"));
  for(q = 5, 13, if(!isprime(q), next); print("  q=", q, " a_q=", ellap(E, q), " ordinary ", ellap(E, q) % q != 0, "  serre witnesses ", serre(E, q, 3000)));
  }
