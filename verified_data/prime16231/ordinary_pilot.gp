\\ Input p is supplied on standard input by ordinary_pilot.ps1.
default(parisizemax, 256000000);
E = ellinit([0,1,1,-2,0]);
print("PARI version: ", version());
print("model: ", E[1..5], ", p: ", p, ", a_p: ", ellap(E,p));
if (!isprime(p) || 389 % p == 0 || ellap(E,p) % p == 0, error("good ordinary control prime required"));
t0 = getwalltime();
iferr(D2 = ellpadicL(E,p,4,[0,0],2,1), e, print("PILOT_FAILED: ", e); quit(2));
if (type(D2) != "t_PADIC", print("PILOT_FAILED: derivative has unexpected type"); quit(3));
print("ellpadicL derivative: ", D2, ", absolute precision: ", padicprec(D2,p));
h = log(1+p+O(p^8));
C2 = D2/(2*h^2);
print("D2/(2*log(1+p)^2): ", C2, ", absolute precision: ", padicprec(C2,p));
print("GP wall ms: ", getwalltime()-t0);
print("PILOT_COMPLETE");
quit
