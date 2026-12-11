\\ Rank-3 census, step 3: R_gamma(5077a1) at every good prime 5 <= q <= QMAX (kernel.gp, audited in audit.log).
\\ Writes census.csv: q,a_q,m,class,v_R,digit,method
\\   class  = ordinary | anomalous (q | m) | supersingular (a_q == 0 mod q)
\\   v_R    = v_q(R_gamma);  digit = (R_gamma / q^v_R) mod q (leading q-adic digit); blank when not computed
\\   method = kernel (Cartier e mod q + EDS + even sigma series) | pari (ellpadicregulator, used when psi_2(U) == 0 mod q
\\            for a polarization point, or when a q | m prime has v_R >= 0 so that the kernel's R mod Z_q is not enough)
\\ Kernel precision: q not | m -> R mod q^2 (v_R exact if v_R <= 1; a prime with v_R >= 2 is recomputed by PARI);
\\                   q | m     -> R mod Z_q (v_R exact if v_R <= -1).
default(parisize, "1G"); default(parisizemax, "4G");
read("kernel.gp");
QMAX = 100000;
E = ellinit(KCUR); B = [[-2,3],[-1,3],[0,2]];
OUT = "census.csv";
\\ (delete census.csv before running: write() appends)
write(OUT, "q,a_q,m,class,v_R,digit,method");
{pari_reg(q, K) = my(L = log(1+q+O(q^K))); ellpadicregulator(E, q, K, B) / L^3;}
t0 = getabstime(); nord = 0; nss = 0; nan = 0; npari = 0; nAbad = 0; hits = List();
{forprime(q = 5, QMAX, if(q == 5077, next);
  my(ap = ellap(E, q), m = q + 1 - ap, cls, r = 0, v, dg, meth = "kernel", R);
  if(ap % q == 0, nss++; write(OUT, Str(q, ",", ap, ",", m, ",supersingular,,,")); next);
  cls = if(m % q == 0, nan++; "anomalous", nord++; "ordinary");
  my(ce = cartier_e(E, q)); if(Mod(ce[2], q) != ap, nAbad++);   \\ Cartier A == a_q mod q (check)
  r = kreg(E, q, ce[1], 7);
  if(r != 0, R = r[1]; v = valuation(R, q));
  \\ hand off to PARI when the kernel cannot decide
  if(r == 0 || (cls == "anomalous" && v >= 0) || (cls == "ordinary" && v >= 2),
     meth = "pari"; npari++; R = pari_reg(q, 8); v = valuation(R, q));
  dg = lift(R / q^v + O(q));
  write(OUT, Str(q, ",", ap, ",", m, ",", cls, ",", v, ",", dg, ",", meth));
  if(v >= 1 || cls == "anomalous", listput(hits, [q, ap, m, cls, v, dg, meth]));
  if(q % 10000 < 10 && q > 1000, print("progress q=", q, "  ", (getabstime()-t0)\1000, " s")));}
{print("\nprimes 5 <= q <= ", QMAX, ", q != 5077: ordinary (incl. anomalous) = ", nord + nan, "  [non-anomalous ", nord, ", anomalous ", nan,
   "]   supersingular = ", nss, "   PARI fallbacks = ", npari, "   Cartier A != a_q mod q: ", nAbad, "   time = ", (getabstime()-t0)\1000, " s");}
print("anomalous and exceptional (v_R >= 1) primes [q, a_q, m, class, v_R, digit, method]:");
foreach(hits, h, print("  ", h));
quit;
