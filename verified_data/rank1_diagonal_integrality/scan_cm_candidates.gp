\\ Clean-room PARI/GP scan for 389a1 basic invariants and fixed CM field K candidates
\\ satisfying Castella-Hsieh Thm A-B & DR 2016 hypotheses simultaneously at q = 5, 7, 11, 13.

{
E = ellinit([0, 1, 1, -2, 0]);
P = [0, 0];
Q = [1, 0];

print("=== 389a1 basic data ===");
print("Conductor = ", ellglobalred(E)[1], "  Delta = ", E.disc);
forprime(q = 5, 13,
  ap = ellap(E, q);
  m = q + 1 - ap;
  print("q=", q, " ap=", ap, " #E(Fq)=", m, " ord=", (ap%q != 0), " anom=", (m%q == 0));
);

print("\n=== Formal group logs log_q(P), log_q(Q) at q=5,7,11,13 ===");
forprime(q = 5, 13,
  m = q + 1 - ellap(E, q);
  Pm = ellmul(E, P, m);
  Qm = ellmul(E, Q, m);
  lp = ellpadiclog(E, q, 10, Pm) / m;
  lq = ellpadiclog(E, q, 10, Qm) / m;
  print("q=", q, " m=", m, " v(logP)=", valuation(lp, q), " logP=", lp);
  print("        v(logQ)=", valuation(lq, q), " logQ=", lq);
);

print("\n=== Fundamental D_K < 0: 389 inert, 5,7,11,13 ALL split, L(E^K,1) != 0 ===");
cnt = 0;
qs = [5, 7, 11, 13];
for(d = 3, 1000,
  D = -d;
  if(!isfundamental(D), next);
  if(kronecker(D, 389) != -1, next);
  if(kronecker(D, 5) != 1 || kronecker(D, 7) != 1 || kronecker(D, 11) != 1 || kronecker(D, 13) != 1, next);
  ED = ellinit(elltwist(E, D));
  Lval = lfun(ED, 1);
  if(abs(Lval) < 1e-6, next);
  K = bnfinit(x^2 - D);
  hK = K.no;
  cy = K.cyc;
  ords = vector(4, i,
    my(qq = qs[i], Pq = idealprimedec(K, qq)[1]);
    my(v = bnfisprincipal(K, Pq, 0));
    if(#cy == 0, 1, lcm(vector(#cy, j, cy[j]/gcd(cy[j], v[j]))))
  );
  print("D=", D, " hK=", hK, " cl=", cy, " ords(5,7,11,13)=", ords, " L(E^K,1)=", Strprintf("%.8f", Lval));
  cnt++;
);
}
quit;
