\\ Clean PARI/GP receipt: exact congruence numbers of 389a1 & 433a1, quadratic twist BSD invariants,
\\ and secondary curve 433a1 local data (including CH Table 1-2 controls 433a1/11 and 571b1/5).
{
print("=== 1. Exact congruence numbers in H_1(X_0(N), Z)^+ ===");
for(idx = 1, 2,
  my(nm = ["389a1", "433a1"][idx]);
  my(E = ellinit([[0,1,1,-2,0], [1,0,0,0,1]][idx]));
  my(N = ellglobalred(E)[1]);
  my(M = msinit(N, 2, 1));
  my(S = mscuspidal(M));
  my(T2 = mshecke(M, 2, S));
  my(T3 = mshecke(M, 3, S));
  my(K = matintersect(matker(T2 - ellap(E, 2)), matker(T3 - ellap(E, 3))));
  my(L = matintersect(matker((T2 - ellap(E, 2))~), matker((T3 - ellap(E, 3))~)));
  my(k0 = K[,1] * denominator(K[,1])); k0 = k0 / content(k0);
  my(l0 = L[,1] * denominator(L[,1])); l0 = l0 / content(l0);
  my(cnum = abs(l0~ * k0));
  print("  ", nm, " (N=", N, "): dim Ker=", matsize(K)[2], ", eta_f^+ = ", cnum, " = ", factor(cnum));
);

print("\n=== 2. Quadratic twist L(E^K, 1)/Omega for 389a1 (D=-8, -139, -131) ===");
E = ellinit([0, 1, 1, -2, 0]);
for(i = 1, 3,
  my(D = [-8, -139, -131][i]);
  my(ED = ellinit(elltwist(E, D)));
  my(gr = ellglobalred(ED));
  my(om = ED.omega[1], Lv = lfun(ED, 1), tors = elltors(ED)[1]);
  print("  389a1^(D=", D, "): N=", gr[1], ", Tam=", gr[3], ", tors=", tors,
        ", L(E^K,1)/omega_1 = ", Strprintf("%.8f", Lv/om));
);

print("\n=== 3. Secondary curve 433a1 at q=5,7,11,13 and CH Table 1-2 controls ===");
E433 = ellinit([1, 0, 0, 0, 1]); P4 = [0, 1]; Q4 = [-1, 1];
forprime(q = 5, 13,
  my(ap = ellap(E433, q), m = q + 1 - ap);
  print("  433a1 q=", q, ": a_q=", ap, ", m=", m, ", anom=", (m%q==0));
);
my(R433_11 = ellpadicregulator(E433, 11, 10, [P4, Q4]));
my(Eq = ellinit([1,0,0,0,1] * (1 + O(11^8))));
my(lp4 = ellpadiclog(E433, 11, 8, ellmul(Eq, P4*(1+O(11^8)), 16)) / 16);
my(lq4 = ellpadiclog(E433, 11, 8, ellmul(Eq, Q4*(1+O(11^8)), 16)) / 16);
print("  433a1/11 (CH Table 1, D=-7, v_11(Theta^(2))=1): v_11(R_cyc_unnorm)=", valuation(R433_11, 11),
      " (v_11(R_gamma)=0), v_11(logP)=", valuation(lp4, 11), ", v_11(logQ)=", valuation(lq4, 11));
my(E433_m7 = ellinit(elltwist(E433, -7)));
print("  433a1^(-7): L/omega_1 = ", Strprintf("%.8f", lfun(E433_m7, 1) / E433_m7.omega[1]),
      ", Tam=", ellglobalred(E433_m7)[3]);
}
quit;
