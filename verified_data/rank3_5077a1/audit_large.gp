\\ RC-3 sampled audit at large q: kernel (Cartier e mod q) vs ellpadicregulator mod q^2 at ordinary primes near 1e3, 1e4, 3e4, 1e5.
default(parisize,"2G"); default(parisizemax,"6G");
read("kernel.gp");
E = ellinit(KCUR); B = [[-2,3],[-1,3],[0,2]];
QS = List(); foreach([1000, 10000, 30000, 99000], q0, my(q = q0, c = 0); while(c < 3, q = nextprime(q+1); my(ap = ellap(E,q)); if(ap % q && (q+1-ap) % q, listput(QS, q); c++)));
okall = 1;
{foreach(Vec(QS), q, my(K = 6, t0 = getabstime(), L = log(1+q+O(q^K)), RP = ellpadicregulator(E,q,K,B)/L^3, c = cartier_e(E,q), rk = kreg(E,q,c[1],7)[1], ok);
  ok = valuation(rk - RP, q) >= 2 && valuation(rk,q) == valuation(RP,q) && Mod(c[2],q) == ellap(E,q);
  okall = okall && ok;
  print("q=", q, "  v(R_PARI)=", valuation(RP,q), "  v(R_ker)=", valuation(rk,q), "  v(R_ker - R_PARI)=", valuation(rk-RP,q), " (need >= 2)  A==a_q: ", Mod(c[2],q)==ellap(E,q), "  ", (getabstime()-t0)\1000, " s", if(ok,"","  <-- FAIL")));}
print("sampled large-q audit, all agree mod q^2: ", okall);
quit;
