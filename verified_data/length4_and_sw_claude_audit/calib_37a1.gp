read("len1_via_twists.gp");
E = ellinit([0,0,1,-1,0]); M0 = msfromell(E,1); M = M0[1]; xp = M0[2];
A = adm(E, 10); print("37a1 admissible: ", A);
lt(l) = { my(g = znprimroot(l), T = vector(l-1), x = Mod(1,l)); for(k=0,l-2, T[lift(x)] = k%5; x *= g); T };
{ foreach(A, l, my(r = len1(E, l), T = lt(l), Dd = sum(a=1,l-1, T[a]*mseval(M,xp,[oo,a/l])));
  print("l=", l, "  twist D=", r[2], " (|imag| ", r[3], ", ", r[4], " s)   direct D=", Dd, "   mod5 twist/direct: ", lift(Mod(numerator(bestappr(r[2],10)),5)/denominator(bestappr(r[2],10))), " / ", lift(Mod(numerator(Dd),5)/denominator(Dd)))); }
quit
