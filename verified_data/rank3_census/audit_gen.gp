\\ RC-5 step 2a: audit kernel_gen.gp against PARI ellpadicregulator on all good ordinary 5 <= q <= 300 (+ 5077a1 control).
default(parisize, "1G"); default(parisizemax, "4G");
read("kernel_gen.gp");
{CURVES = [["5077a1",  [0,0,1,-7,6],     [[-2,3],[-1,3],[0,2]]],
          ["11197a1", [1,-1,1,-6,0],    [[0,0],[-1,2],[-2,1]]],
          ["11642a1", [1,-1,0,-16,28],  [[2,-2],[3,-2],[4,2]]],
          ["12279a1", [0,-1,1,-10,12],  [[1,1],[4,-5],[-2,-5]]],
          ["13766a1", [1,0,1,-23,42],   [[3,-4],[-1,-8],[2,-4]]]];}
{foreach(CURVES, cv, my(K0 = kinit(cv[2], cv[3]), E = K0[1], ok = 0, bad = 0, skip = 0, nan = 0, t0 = getabstime());
  print("=== ", cv[1], "  c = ", K0[3], "  c1(e) = ", K0[5], "  c2(e) = ", K0[6], "  delta-lcm of U = ", K0[7]);
  forprime(q = 5, 300, if(E.disc % q == 0, next); my(ap = ellap(E, q), m = q + 1 - ap, r, Rp, L, diff, need);
    if(ap % q == 0, next);
    r = kreg(K0, q, cartier_e(E, q)[1], 7);
    if(r == 0, skip++; next);
    L = log(1 + q + O(q^8)); Rp = ellpadicregulator(E, q, 8, cv[3]) / L^3;
    need = if(m % q == 0, nan++; 0, 2);           \\ anomalous: agree mod Z_q; else mod q^2
    diff = valuation(r[2] - Rp, q);
    if(diff >= need, ok++, bad++; print("  MISMATCH q=", q, " m=", m, " v(kernel)=", valuation(r[2],q), " v(PARI)=", valuation(Rp,q), " v(diff)=", diff)));
  print("  q <= 300 good ordinary: agree ", ok, "  mismatch ", bad, "  kernel-skipped (q | delta or q | psi_2) ", skip, "  (anomalous among checked: ", nan, ")  ", (getabstime()-t0)\1000, " s"));}
quit;
