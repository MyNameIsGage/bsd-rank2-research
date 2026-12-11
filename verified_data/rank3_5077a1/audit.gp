\\ Rank-3 census, step 2: audit the kernel (kernel.gp) against PARI.
\\ (a) EDS vs exact multiples: W_k == +-d(kU) and x W_k^2 - W_{k-1}W_{k+1} == A(kU) modulo M = 11^200, k = 2..60, 6 points.
\\ (b) Every good prime 5 <= q <= 300 and q = 887: R_kernel (Cartier e mod q) vs R_PARI = ellpadicregulator(E,q,8,B)/L^3,
\\     plus R_kernel with e* = b2 - 12*ellpadics2 (exact unit root) to show the remaining error is the e-truncation.
default(parisize,"1G"); default(parisizemax,"4G");
read("kernel.gp");
E = ellinit(KCUR); B = [[-2,3],[-1,3],[0,2]];
M = 11^200; bad = 0; tot = 0;
{foreach(PTS, U, my(Wi = psi_init(E,U)); for(k = 2, 60, my(V = eds(Wi, k, M), P = ellmul(E,U,k), d = sqrtint(denominator(P[1])), A = numerator(P[1]));
   tot++; if((V[2] != d && V[2] != -d) || U[1]*V[2]^2 - V[1]*V[3] != A, bad++; print("mismatch U=",U," k=",k))));}
print("(a) EDS vs exact ellmul mod 11^200: ", tot - bad, "/", tot, " agree");
print("\n(b) q | a_q | m | class | v(R_PARI) | v(R_ker) | v(R_ker - R_PARI) | needed | v(R_ker(e*) - R_PARI)");
cnt = Map(); fails = List();
{forprime(q = 5, 1000, if(q > 300 && q != 887, next);
  my(ap = ellap(E,q), m = q + 1 - ap, cls, L = log(1+q+O(q^10)), RP, c, r, rs, es, need, ag, row);
  cls = if(ap % q == 0, "supersingular", if(m % q == 0, "anomalous", "ordinary"));
  if(cls == "supersingular", print(q, " | ", ap, " | ", m, " | supersingular | skipped"); mapput(cnt, cls, if(mapisdefined(cnt,cls), mapget(cnt,cls), 0) + 1); next);
  RP = ellpadicregulator(E, q, 8, B) / L^3;
  c = cartier_e(E, q); r = kreg(E, q, c[1], 7);
  es = E.b2 - 12*ellpadics2(E, q, 8);
  if(r == 0, print(q, " | ", ap, " | ", m, " | ", cls, " | ", valuation(RP,q), " | kernel n/a (psi_2(U) == 0 mod q): PARI fallback");
     mapput(cnt, "fallback", if(mapisdefined(cnt,"fallback"), mapget(cnt,"fallback"), 0) + 1); next);
  rs = kreg(E, q, es, 7);
  need = if(cls == "anomalous", 0, 2);       \\ R mod Z_q (RC-2) resp. R mod q^2
  ag = (valuation(r[1] - RP, q) >= need) && (valuation(r[1],q) == valuation(RP,q) || min(valuation(r[1],q), valuation(RP,q)) >= need);
  if(!ag, listput(fails, q));
  mapput(cnt, cls, if(mapisdefined(cnt,cls), mapget(cnt,cls), 0) + 1);
  print(q, " | ", ap, " | ", m, " | ", cls, " | ", valuation(RP,q), " | ", valuation(r[1],q), " | ", valuation(r[1]-RP,q), " | >= ", need, " | ", valuation(rs[1]-RP,q), if(ag, "", "   <-- FAIL")));}
print("\ncounts: ", Mat(cnt), "   failures: ", Vec(fails));
quit;
