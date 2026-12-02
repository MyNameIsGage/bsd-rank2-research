\\ Exploration: is the Manin-side T^2 vector at p = 107 consistent with the supersingular
\\ p-adic BSD formula (Bernardi--Perrin-Riou) with Sha = 1, as PARI's ellpadicbsd states it?
\\ PARI's ellpadicbsd forms (1 - F/p)^(-2) * L^(r)(0) * tors^2/(Tam * r!) in the basis
\\ (omega, phi(omega)), F = [0,-p;1,a_p], and documents it as conjecturally Reg_p * #Sha.
\\ The 11a1 control fixed PARI's vector = (L^+ log^+, -L^- log^-), so
\\ L^(2)(0) = 2 log(1+p)^2 * (c2^+/p, -c2^-/p).  Inputs: the c2 residues from the layer runs.
\\ GP tracks the p-adic precision of the inputs through the formula.
p = 107; E = ellinit([0,1,1,-2,0]);
C2P = if(type(C2PLUS)=="t_PADIC", C2PLUS, 21 + O(p));
C2M = if(type(C2MINUS)=="t_PADIC", C2MINUS, 76 + O(p));
h = log(1 + p + O(p^12));
V = [C2P/p, -C2M/p]~;
U = 2*h^2*V;
F = [0,-p;1,ellap(E,p)];
lhs = (matid(2) - F/p)^(-2) * U * elltors(E)[1]^2 / (ellglobalred(E)[3] * 2!);
R = ellpadicregulator(E, p, 10, [[0,0],[1,0]]);
print("PARI ", version(), "; Tam=", ellglobalred(E)[3], " tors=", elltors(E)[1]);
print("Manin side  (1-F/p)^-2 L''(0)/2 = ", lhs~);
print("Regulator   ellpadicregulator    = ", R);
print("ratios lhs/R = ", [lhs[1]/R[1], lhs[2]/R[2]], "  (2 = full/connected real period, 389a1 has two real components)");
D = lhs~/2 - R;
print("full-period lhs/2 - Reg_p*#Sha(=1): ", D, "  zero to the input precision: ", D == 0);
quit
