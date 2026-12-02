NPREC = 3;
\\ PARI built-in overconvergent p-adic L-function of 389a1 at the supersingular p = 107.
\\ Usage: gp -fq pari_oms_107.gp  (reads optional n from the variable NPREC if set)
\\ Output is in PARI's D_p basis (omega, phi(omega)); see README for the dictionary.
default(parisizemax, 11000000000);
p = 107; n = if(type(NPREC)=="t_INT", NPREC, 6);
E = ellinit([0,1,1,-2,0]);
[M, phi] = msfromell(E, 1);
if(denominator(phi) != 1 || ellap(E,p) != 0, error("unexpected setup"));
print("PARI ", version(), "; p=", p, "; n=", n, "; a_p=", ellap(E,p));
t0 = getwalltime();
Wp = mspadicinit(M, p, n, 1);
print("mspadicinit done ms=", getwalltime()-t0);
mu = mspadicmoments(Wp, phi);
print("mspadicmoments done ms=", getwalltime()-t0);
S = mspadicseries(mu);
print("series_omega = ", S[1]);
print("series_phiomega = ", S[2]);
for(r=0, 2, print("mspadicL r=", r, " : ", mspadicL(mu, 0, r)));
h = log(1+p+O(p^(n+4)));
print("T2_from_derivative = ", mspadicL(mu,0,2)/(2*h^2));
print("total ms=", getwalltime()-t0);
quit
