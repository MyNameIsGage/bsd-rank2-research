/* Claude audit B2: cyclotomic (lambda,mu) of 389a1 and of its D=-7 twist (via PARI's quadratic-twist argument),
   q = 5..47. The direct computation on the conductor-19061 twist model is in B_lambdamu_direct.gp (one q per run). */
default(parisizemax,8*10^9); default(parisize,10^9);
E=ellinit([0,1,1,-2,0]);
t=getabstime();
foreach([5,11,13,17,19,23,29,31,37,41,43,47],q, print("q=",q," a_q=",ellap(E,q)," E:",ellpadiclambdamu(E,q)," twist(D=-7):",ellpadiclambdamu(E,q,-7)," ms=",getabstime()-t));
