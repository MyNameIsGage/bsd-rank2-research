\\ RC-4: integrality of the measure. s = x^+/Omega_0 is PARI's msfromell(E,1) symbol (pinned by the Birch twist check in audit_c3.log);
\\ mu = (alpha^-k s - alpha^-(k+1) s)/2 is Z_p-valued for odd p if s is Z-valued on all Manin-symbol generators.
default(parisizemax, 4000000000);
E = ellinit([0,0,1,-7,6]); [M, phi] = msfromell(E, 1);
v = mseval(M, phi);
print("number of generators: ", #v, "   all values integral: ", denominator(v) == 1, "   content (gcd of values) = ", content(v), "   max |value| = ", vecmax(abs(v)));
print("Manin constant via ellweilcurve (Smith invariants of the lattice inclusion): ", ellweilcurve(E)[2]);
quit;
