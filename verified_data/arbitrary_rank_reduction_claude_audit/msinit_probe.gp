\\ Probe: can PARI build exact weight-2 plus modular symbols at level 234446?
default(parisizemax, 30000000000);
E = ellinit([1,-1,0,-79,289]);
t0 = getabstime();
M = msinit(234446, 2, 1);
print("msinit ms: ", getabstime()-t0, "  dim: ", msdim(M));
t0 = getabstime();
X = msfromell(E, 1);
print("msfromell ms: ", getabstime()-t0);
quit
