\\ RC-5 extension (beyond the four requested): census for 16811a1, 18097b1, 18562c1, 18745a1
\\ (kernel_gen.gp, audited in audit_gen.log). One CSV per curve: q,a_q,m,class,v_R,digit,method (as RC-3 census.csv).
\\ method = kernel, or pari when the kernel cannot decide (q | delta, q | psi_2(U), anomalous with v >= 0, ordinary with v >= 2).
\\ Also writes hits.gp: HITS = [[label, q, a_q, m, class, v_R, digit, method], ...] for v_R >= 1 or anomalous.
default(parisize, "1G"); default(parisizemax, "4G");
read("kernel_gen.gp");
QMAX = 100000;
{CURVES = [["16811a1", [0,0,1,-1,6],      [[0,2],[1,2],[-2,0]]],
           ["18097b1", [1,1,1,-10,6],     [[2,-1],[0,2],[3,-6]]],
           ["18562c1", [1,0,1,-20,30],    [[3,-1],[2,-2],[-1,7]]],
           ["18745a1", [0,1,1,-146,636],  [[9,-12],[7,2],[58/9,44/27]]]];}
HITS = List();
{foreach(CURVES, cv, my(K0 = kinit(cv[2], cv[3]), E = K0[1], OUT = Str("census_", cv[1], ".csv"), t0 = getabstime(),
     nord = 0, nan = 0, nss = 0, npari = 0, nAbad = 0, nexc = 0);
  write(OUT, "q,a_q,m,class,v_R,digit,method");
  forprime(q = 5, QMAX, if(E.disc % q == 0, next);
    my(ap = ellap(E, q), m = q + 1 - ap, cls, r, v, dg, meth = "kernel", R);
    if(ap % q == 0, nss++; write(OUT, Str(q, ",", ap, ",", m, ",supersingular,,,")); next);
    cls = if(m % q == 0, nan++; "anomalous", nord++; "ordinary");
    my(ce = cartier_e(E, q)); if(Mod(ce[2], q) != ap, nAbad++);
    r = kreg(K0, q, ce[1], 7);
    if(r != 0, R = r[2]; v = valuation(R, q));
    if(r == 0 || (cls == "anomalous" && v >= 0) || (cls == "ordinary" && v >= 2),
       meth = "pari"; npari++; R = ellpadicregulator(E, q, 8, cv[3]) / log(1+q+O(q^8))^3; v = valuation(R, q));
    dg = lift(R / q^v + O(q));
    write(OUT, Str(q, ",", ap, ",", m, ",", cls, ",", v, ",", dg, ",", meth));
    if(v >= 1, nexc++);
    if(v >= 1 || cls == "anomalous", listput(HITS, [cv[1], q, ap, m, cls, v, dg, meth])));
  print(cv[1], ": good q in [5, ", QMAX, "]: ordinary non-anomalous ", nord, ", anomalous ", nan, ", supersingular ", nss,
        ";  exceptional (v >= 1) ", nexc, ";  PARI fallbacks ", npari, ";  Cartier A != a_q: ", nAbad, ";  ", (getabstime()-t0)\1000, " s"));}
write("hits_ext.gp", Str("HITS = ", Vec(HITS), ";"));
print("\nanomalous and exceptional primes [label, q, a_q, m, class, v_R, digit, method]:");
foreach(HITS, h, print("  ", h));
quit;
