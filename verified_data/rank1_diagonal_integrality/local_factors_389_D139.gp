\\ Exact PARI/GP computation of all local q-adic factors in Castella-Hsieh Thm 5.5
\\ for E = 389a1, K = Q(sqrt(-139)), order-3 unramified psi (g = theta_psi, chi = psi^2)
\\ across q = 5, 7, 11, 13 (plus secondary curves/primes for comparison).
{
E = ellinit([0, 1, 1, -2, 0]);
P = [0, 0];
Q = [1, 0];
K = bnfinit(y^2 + 139);

print("=== 389a1 + K = Q(sqrt(-139)) (h_K=3, psi order 3, chi=psi^2) at q = 5, 7, 11, 13 ===");
forprime(q = 5, 13,
  my(ap = ellap(E, q), m = q + 1 - ap);
  \\ Unit root alpha_q of x^2 - ap*x + q = 0 in Z_q
  my(roots = polrootspadic(x^2 - ap*x + q, q, 12));
  my(al = if(valuation(roots[1], q) == 0, roots[1], roots[2]));
  my(bk = (1 - al/q) / (1 - 1/al));
  my(lp = ellpadiclog(E, q, 12, ellmul(E, P, m)) / m);
  my(lq = ellpadiclog(E, q, 12, ellmul(E, Q, m)) / m);
  my(E0f = 1 - q / al^2);
  my(E1f = 1 - 1 / al^2);
  my(Rcyc = ellpadicregulator(E, q, 10, [P, Q]));
  print("\n--- q = ", q, " ---");
  print("  a_q = ", ap, ", #E(F_q) = ", m, ", ord = ", (ap%q != 0), ", anom = ", (m%q == 0));
  print("  alpha_q = ", al + O(q^5));
  print("  v_q(1 - q^-1*alpha_q) = ", valuation(1 - al/q, q),
        ", v_q(1 - alpha_q^-1) = ", valuation(1 - 1/al, q),
        ", v_q(BK factor) = ", valuation(bk, q));
  print("  v_q(E_0(f)) = ", valuation(E0f, q), ", v_q(E_1(f)) = ", valuation(E1f, q));
  print("  v_q(log_q(P)) = ", valuation(lp, q), ", v_q(log_q(Q)) = ", valuation(lq, q),
        ", v_q(Log_q(P^Q)) = ", min(valuation(lp, q), valuation(lq, q)));
  print("  v_q(BK * Log_q(P^Q)) = ", valuation(bk, q) + min(valuation(lp, q), valuation(lq, q)));
  print("  log_q(P)/q mod q^3 = ", lift((lp/q) + O(q^3)),
        ", log_q(Q)/q mod q^3 = ", lift((lq/q) + O(q^3)));
  print("  v_q(R_cyc) = ", valuation(Rcyc, q));
  if(q % 3 == 1,
    my(z = polrootspadic(x^2 + x + 1, q, 12));
    print("  q splits in L=Q(zeta_3); roots z1, z2 mod q^3 = ", lift(z[1]+O(q^3)), ", ", lift(z[2]+O(q^3)));
    print("  v_q(1 - alpha_q^-1 * z1) = ", valuation(1 - z[1]/al, q),
          " (val mod q^3 = ", lift((1 - z[1]/al) + O(q^3)), ")");
    print("  v_q(1 - alpha_q^-1 * z2) = ", valuation(1 - z[2]/al, q),
          " (val mod q^3 = ", lift((1 - z[2]/al) + O(q^3)), ")");
    print("  v_q(1 - z1/z2) = ", valuation(1 - z[1]/z[2], q));
  ,
    print("  q inert in L=Q(zeta_3); Norm_{Q_q(z3)/Q_q}(1 - alpha_q^-1*z3) = ",
          1 + 1/al + 1/al^2 + O(q^4), " => v_Q(1 - alpha_q^-1*chi(qbar)) = ",
          valuation(1 + 1/al + 1/al^2, q));
  );
);

print("\n=== Extended scan of 389a1 + K=Q(sqrt(-139)) for good ordinary split q <= 1000 ===");
n_tot = 0; n_anom = 0; n_eul_hit = 0; n_log2 = 0; n_e1_hit = 0; n_irreg = 0;
eul_hits = List(); anom_hits = List(); log2_hits = List(); e1_hits = List(); irreg_hits = List();
forprime(q = 5, 1000,
  if(q == 389 || kronecker(-139, q) != 1, next);
  my(ap = ellap(E, q));
  if(ap % q == 0, next); \\ supersingular
  n_tot++;
  my(Pq = idealprimedec(K, q)[1]);
  my(v = bnfisprincipal(K, Pq, 0)[1]);
  if(v == 0, n_irreg++; listput(irreg_hits, q); next);
  my(m = q + 1 - ap);
  if(m % q == 0, n_anom++; listput(anom_hits, q));
  if((ap - 1) % q == 0 || (ap + 1) % q == 0, n_e1_hit++; listput(e1_hits, [q, ap]));
  if(q % 3 == 1 && (ap^2 + ap + 1) % q == 0, n_eul_hit++; listput(eul_hits, [q, ap]));
  my(lp = ellpadiclog(E, q, 4, ellmul(E, P, m)) / m);
  my(lq = ellpadiclog(E, q, 4, ellmul(E, Q, m)) / m);
  if(min(valuation(lp, q), valuation(lq, q)) >= 2, n_log2++; listput(log2_hits, q));
);
print("Good ordinary split primes q <= 1000: total=", n_tot);
print("  Irregular (chi(q)=1, alpha_g=beta_g, Hida uniqueness/DR Hyp III fails): ", n_irreg, " -> ", Vec(irreg_hits));
print("  Anomalous (a_q = 1 mod q, 1-alpha_q^-1 = 0 mod q): ", n_anom, " -> ", Vec(anom_hits));
print("  E_1(f) zero (a_q = +-1 mod q): ", n_e1_hit, " -> ", Vec(e1_hits));
print("  CM adjoint Euler zero (1 - alpha_q^-1*chi(qbar) = 0 mod Q): ", n_eul_hit, " -> ", Vec(eul_hits));
print("  Double formal-log vanishing (v_q(Log_q(P^Q)) >= 2): ", n_log2, " -> ", Vec(log2_hits));
}
quit;
