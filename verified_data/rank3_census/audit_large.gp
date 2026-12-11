\\ RC-5 step 2c: sampled audit of kernel_gen.gp against PARI ellpadicregulator at large q: for each curve, the first good
\\ ordinary prime after each of 10 points spread over (1000, 1e5], plus every anomalous prime in (1000, 1e5] (kernel R mod Z_q).
default(parisize, "2G"); default(parisizemax, "6G");
read("kernel_gen.gp");
{CURVES = [["11197a1", [1,-1,1,-6,0],   [[0,0],[-1,2],[-2,1]]],
           ["11642a1", [1,-1,0,-16,28], [[2,-2],[3,-2],[4,2]]],
           ["12279a1", [0,-1,1,-10,12], [[1,1],[4,-5],[-2,-5]]],
           ["13766a1", [1,0,1,-23,42],  [[3,-4],[-1,-8],[2,-4]]]];}
{foreach(CURVES, cv, my(K0 = kinit(cv[2], cv[3]), E = K0[1], Q = List(), ok = 0, bad = 0, t0 = getabstime());
  for(i = 0, 9, my(q = nextprime(1000 + i * 11000 + 37 * i)); while(E.disc % q == 0 || ellap(E, q) % q == 0, q = nextprime(q + 1)); listput(Q, q));
  forprime(q = 1001, 100000, if(E.disc % q == 0, next); if((q + 1 - ellap(E, q)) % q == 0, listput(Q, q)));
  foreach(Q, q, my(m = q + 1 - ellap(E, q), r = kreg(K0, q, cartier_e(E, q)[1], 7), Rp, need = if(m % q == 0, 0, 2), d);
    Rp = ellpadicregulator(E, q, 6, cv[3]) / log(1 + q + O(q^6))^3;
    d = if(r == 0, "n/a", valuation(r[2] - Rp, q));
    if(r != 0 && d >= need, ok++, bad++);
    print("  ", cv[1], " q = ", q, if(m % q == 0, " (anomalous)", ""), "  v(R) PARI ", valuation(Rp, q), "  v(kernel - PARI) = ", d, " (need >= ", need, ")"));
  print(cv[1], ": large-q sample agree ", ok, ", mismatch/n.a. ", bad, "   ", (getabstime()-t0)\1000, " s"));}
quit;
