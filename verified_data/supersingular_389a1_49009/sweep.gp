\\ Supersingular sweep for 389a1 = [0,1,1,-2,0] over odd primes p < 49009.
\\ p is supersingular iff p | a_p; for p >= 5 Hasse forces a_p = 0.
E = ellinit([0,1,1,-2,0]);
if(E.disc != 389 || ellglobalred(E)[1] != 389, error("wrong curve"));
B = 49009;
ss = List(); nodd = 0;
forprime(p = 3, B - 1, nodd++; a = ellap(E, p); if(a % p == 0, listput(ss, [p, a])));
print("PARI ", version());
print("bound ", B, " (exclusive); odd primes checked ", nodd);
print("supersingular count ", #ss);
print("supersingular [p, a_p] ", Vec(ss));
print("all a_p zero ", vecmax(apply(v -> abs(v[2]), Vec(ss))) == 0);
print("a_2 ", ellap(E, 2), "; a_389 (bad) ", ellap(E, 389));
quit
