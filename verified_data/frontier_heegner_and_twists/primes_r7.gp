/* Primes in (48889, 49010] on 389a1: primality, a_p, ordinarity, anomaly (Claude, 2026-12-01). */
E = ellinit([0,1,1,-2,0]);
print("48893 = ", factor(48893));
L = List(); forprime(p = 48890, 49010, listput(L, [p, ellap(E,p), ellap(E,p) % p != 0, (p + 1 - ellap(E,p)) % p != 0]));
print("primes (p, a_p, ordinary, nonanomalous): ", L);
