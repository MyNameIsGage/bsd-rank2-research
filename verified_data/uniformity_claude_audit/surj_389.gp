/* Serre (1972, Prop. 19) witnesses for surjectivity of rho-bar_{389a1, l}, 5 <= l <= 400 */
E = ellinit([0,1,1,-2,0]);
serre(l) = { my(w1=0,w2=0,w3=0,ap,d,u); forprime(p = 3, 50000, if(p == 389 || p == l, next); ap = ellap(E,p); d = Mod(ap^2-4*p, l);
  if(!w1 && d != 0 && !issquare(d), w1 = p); if(!w2 && d != 0 && issquare(d) && Mod(ap,l) != 0, w2 = p);
  u = Mod(ap^2, l)/Mod(p, l); if(!w3 && u != 0 && u != 1 && u != 2 && u != 4 && u^2-3*u+1 != 0, w3 = p); if(w1 && w2 && w3, break)); [w1,w2,w3]; }
bad = []; forprime(l = 5, 400, if(l == 389, next); my(w = serre(l)); if(!w[1] || !w[2] || !w[3], bad = concat(bad, l)));
print("primes 5..400 (l != 389) lacking a Serre witness: ", bad);
print("isogeny class size of 389a1: ", #ellisomat(E)[1]);
quit;
