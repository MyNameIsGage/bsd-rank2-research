\r heegner_lib.gp
default(realprecision, 60);
E = ellinit([0,1,1,-2,0]); N = 389; D = -7; ell = 5;
beta = 0; for (b = 0, 2*N - 1, if ((b^2 - D) % (4*N) == 0, beta = b; break)); print("beta = ", beta);
F1 = heeg_forms(N, D, 1, beta); F5 = heeg_forms(N, D, ell, (ell*beta) % (2*N));
print("conductor 1 forms: ", F1); print("conductor 5 forms (g^0..g^5): ", F5);
M = vecmax([nterms(f, 60) | f <- concat(F1, F5)]); print("terms for 60 digits: ", M);
an = ellan(E, M);
z1 = heeg_z(an, F1[1]); print("y_K lattice coords: ", latcoords(E, z1)~);
Z = [heeg_z(an, f) | f <- F5];
print("Tr y_5 lattice coords: ", latcoords(E, vecsum(Z))~, "   (a_5 y_K, expect integers)");
P = sum(i = 0, 5, i*Z[i+1]); print("P_5 lattice coords: ", latcoords(E, P)~);
print("x(P_5) = ", ellztopoint(E, P)[1]);
