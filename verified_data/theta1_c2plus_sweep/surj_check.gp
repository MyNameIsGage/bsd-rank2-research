/* Serre (1972, Prop. 19) witnesses for surjectivity of rho-bar_{389a1,l} at the 17
   supersingular primes; same criterion as ../uniformity_claude_audit/surj_389.gp (which
   covered 5 <= l <= 400). Also: 389a1 has no rational isogeny (isogeny class size 1),
   Tamagawa product and torsion order. */
E = ellinit([0,1,1,-2,0]);
serre(l) = { my(w1=0,w2=0,w3=0,ap,d,u); forprime(p = 3, 10^6, if(p == 389 || p == l, next); ap = ellap(E,p); d = Mod(ap^2-4*p, l);
  if(!w1 && d != 0 && !issquare(d), w1 = p); if(!w2 && d != 0 && issquare(d) && Mod(ap,l) != 0, w2 = p);
  u = Mod(ap^2, l)/Mod(p, l); if(!w3 && u != 0 && u != 1 && u != 2 && u != 4 && u^2-3*u+1 != 0, w3 = p); if(w1 && w2 && w3, break)); [w1,w2,w3]; }
L = [107,599,1049,2957,6661,8263,9397,9551,14633,15101,28591,30671,30869,31799,34781,36263,45161];
for (i = 1, #L, my(w = serre(L[i])); print("l=", L[i], " a_l=", ellap(E, L[i]), " Serre witnesses ", w, if(vecmin(w) > 0, " OK", " MISSING")));
print("isogeny class size: ", #ellisomat(E)[1], "  Tamagawa product: ", ellglobalred(E)[3], "  torsion: ", elltors(E)[1], "  conductor: ", ellglobalred(E)[1]);
quit
