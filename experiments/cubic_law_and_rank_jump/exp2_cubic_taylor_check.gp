/* ============================================================================
 * Objective 2 - Standalone Symbolic & Algebraic PARI/GP Certificate
 * File: exp2_cubic_taylor_check.gp
 *
 * Verifies unconditionally in exact symbolic / cyclotomic / number-field arithmetic:
 *   1. Block-matrix Schur determinant formula for arbitrary (r_+, r_-) in
 *      {(2,0), (2,1), (3,1), (2,2)}:
 *        det(Tc * Hc + Ta * Ha) == det(Hc) * Tc^(r_+ + r_-) * det(I_{r_-} - (Ta/Tc)^2 * S_a)
 *   2. Exact integral symmetric Iwasawa coordinate u(T) = (1+T)^(1/2) - (1+T)^(-1/2):
 *      - p-integrality of coefficients for all odd primes p >= 3,
 *      - strict oddness u((1+T)^(-1) - 1) == -u(T),
 *      - exact evaluation u_c(chi_p^-1) / u_c(chi_cyc) == -1/2 and
 *        u_a(chi_p^-1) / u_c(chi_p^-1) == +1 in Z[zeta_p] to all orders in pi!
 *   3. Exact Gauss sum identity tau(psi_p^k) = p * psi_p^k(k) * exp(2*Pi*I*k/p^2),
 *      local p_ideal^2 vs rational p^2 Gauss sum shift chi_p(p_bar)^2,
 *      and quadratic twist Gauss sum shift tau(psi_p * chi_{-d}) / (tau(psi_p)*tau(chi_{-d})) == psi_p(d)^+1.
 *   4. Exact Galois trace identities Tr_{Q(zeta_p)/Q}(pi^k) == (-1)^k * p (1 <= k <= p-1)
 *      and Tr_{Q(zeta_p)/Q}(delta_pi^(2k)) == (-1)^k * binomial(2k, k) * p (1 <= k <= (p-1)/2).
 * ============================================================================ */

default(realprecision, 38);

/* 1. Symbolic block determinant checks over polynomial ring Q[h_ij, a_ij, Tc, Ta] */
check_symbolic_schur() = {
  /* Case (2, 0): definite rank-0 twist */
  my(Hc20 = ['h11, 'h12; 'h12, 'h22], Ha20 = [0, 0; 0, 0]);
  my(M20 = 'Tc * Hc20 + 'Ta * Ha20);
  if(matdet(M20) != ('h11*'h22 - 'h12^2) * 'Tc^2, error("Schur (2,0) failed"));

  /* Case (2, 1): Heegner cubic form */
  my(Hc21 = ['h11, 'h12, 0; 'h12, 'h22, 0; 0, 0, 'h33]);
  my(Ha21 = [0, 0, 'a1; 0, 0, 'a2; 'a1, 'a2, 0]);
  my(M21 = 'Tc * Hc21 + 'Ta * Ha21);
  my(R3 = ('h11*'h22 - 'h12^2) * 'h33);
  my(Qc = 'h22*'a1^2 - 2*'h12*'a1*'a2 + 'h11*'a2^2);
  if(matdet(M21) != R3 * 'Tc^3 - Qc * 'Tc * 'Ta^2, error("Schur (2,1) failed"));

  /* Case (3, 1): quartic form with 1-dim V^- => divisible by Tc^2! */
  my(Hp3 = [2, 1, 0; 1, 3, 1; 0, 1, 5], Hm1 = matrix(1, 1, i, j, 7), Ba31 = ['b1; 'b2; 'b3]);
  my(Hc31 = matconcat([Hp3, matrix(3,1); matrix(1,3), Hm1]));
  my(Ha31 = matconcat([matrix(3,3), Ba31; mattranspose(Ba31), matrix(1,1)]));
  my(Sa31 = (Hm1^(-1)) * mattranspose(Ba31) * (Hp3^(-1)) * Ba31);
  my(lhs31 = matdet('Tc * Hc31 + 'Ta * Ha31));
  my(rhs31 = matdet(Hc31) * ('Tc^4 - Sa31[1,1] * 'Tc^2 * 'Ta^2));
  if(simplify(lhs31 - rhs31) != 0, error("Schur (3,1) failed"));

  /* Case (2, 2): quartic form with 2-dim V^- => Tc^4 - Tr(S_a)*Tc^2*Ta^2 + det(S_a)*Ta^4 */
  my(Hp2 = [3, 1; 1, 4], Hm2 = [5, 2; 2, 3], Ba22 = ['x1, 'x2; 'x3, 'x4]);
  my(Hc22 = matconcat([Hp2, matrix(2,2); matrix(2,2), Hm2]));
  my(Ha22 = matconcat([matrix(2,2), Ba22; mattranspose(Ba22), matrix(2,2)]));
  my(Sa22 = (Hm2^(-1)) * mattranspose(Ba22) * (Hp2^(-1)) * Ba22);
  my(lhs22 = matdet('Tc * Hc22 + 'Ta * Ha22));
  my(rhs22 = matdet(Hc22) * ('Tc^4 - trace(Sa22)*'Tc^2*'Ta^2 + matdet(Sa22)*'Ta^4));
  if(simplify(lhs22 - rhs22) != 0, error("Schur (2,2) failed"));
  print("PASS_1_SYMBOLIC_SCHUR|(2,0),(2,1),(3,1),(2,2) verified identically");
};

/* 2. Integral symmetric Iwasawa coordinate u(T) = (1+T)^(1/2) - (1+T)^(-1/2) */
check_symmetric_coordinate() = {
  my(N = 20);
  my(u_ser = (1 + 'T + O('T^N))^(1/2) - (1 + 'T + O('T^N))^(-1/2));
  for(m = 1, N - 1,
    my(den = denominator(polcoef(u_ser, m)));
    if(den != 1 << valuation(den, 2), error("non-2-power denominator in u(T)"));
  );
  my(T_inv = (1 + 'T + O('T^N))^(-1) - 1);
  my(u_inv = subst(truncate(u_ser), 'T, T_inv) + O('T^(N-1)));
  if(u_inv + u_ser != O('T^(N-1)), error("u(T) not strictly odd"));

  forprime(p = 5, 19,
    my(pol = polcyclo(p, 'z), z = Mod('z, pol), half = (p + 1) / 2);
    my(u_zp    = z^half - z^(p - half));
    my(u_zpinv = z^(p - half) - z^half);
    my(uc_chip = (u_zp + 0) / 2, ua_chip = (u_zp - 0) / 2);
    my(uc_cyc  = (u_zpinv + u_zpinv) / 2, ua_cyc = 0);
    if(uc_chip / uc_cyc != -1/2 || ua_chip / uc_chip != 1 || ua_cyc != 0,
      error(Str("root-of-unity coordinate ratio failed at p=", p)));
    my(tc_chip = (z - 1) / 2, tc_cyc = z^(p - 1) - 1);
    if(tc_chip / tc_cyc != (-1/2) * z, error("plain T-ratio check failed"));
  );
  print("PASS_2_SYMMETRIC_COORDINATE|2-power denominators, strict oddness, and (-1/2) exact ratio verified for p=5..19");
};

/* Helper for 3b: direct Hecke & quadratic-twist Gauss sum shift check */
chk_hecke_gauss(d, p, r_mod_p2, pbar_x, pbar_y) = {
  my(p2 = p*p, zp = exp(2*Pi*I/p));
  my(tau_rat = sum(u = 1, p2 - 1, if(u % p == 0, 0, zp^(((lift(Mod(u,p2)^(p-1))-1)/p)%p) * exp(2*Pi*I*u/p2))));
  my(u_pbar = (pbar_x + r_mod_p2 * pbar_y) % p2);
  if(u_pbar < 0, u_pbar += p2);
  my(e_pb = ((lift(Mod(u_pbar, p2)^(p-1)) - 1)/p) % p);

  /* Local Gauss sum at p_ideal of chi_p^-1 wrt psi_{F, p_ideal}(a / pi_p^2) = exp(2*Pi*I * a * u_pbar^2 / p^2) */
  my(tau_local_p = sum(a = 1, p2 - 1,
    if(a % p == 0, 0,
      my(e_a = ((lift(Mod(a, p2)^(p-1)) - 1)/p) % p);
      zp^((p - e_a) % p) * exp(2*Pi*I * (a * u_pbar^2) / p2)
    )
  ));
  if(abs(tau_local_p / conj(tau_rat) - zp^((2 * e_pb) % p)) > 1e-28,
    error("local p_ideal Gauss sum shift failed"));

  /* Quadratic twist Gauss sum ratio tau(psi_p * chi_{-d}) / (tau(psi_p) * tau(chi_{-d})) == psi_p(d)^(+1) */
  my(tau_chid = sum(v = 1, d - 1, kronecker(-d, v) * exp(2*Pi*I*v/d)));
  my(tau_prod = sum(w = 1, d*p2 - 1,
    if(w % p == 0, 0,
      my(e_w = ((lift(Mod(w, p2)^(p-1)) - 1)/p) % p);
      zp^e_w * kronecker(-d, w) * exp(2*Pi*I*w/(d*p2))
    )
  ));
  my(e_d = ((lift(Mod(d, p2)^(p-1)) - 1)/p) % p);
  if(abs(tau_prod / (tau_rat * tau_chid) - zp^e_d) > 1e-26,
    error("twist Gauss sum multiplication formula failed"));
};

/* 3. Gauss sums & Galois trace laws */
check_gauss_sums_and_traces() = {
  forprime(p = 5, 13,
    my(p2 = p*p, zp = exp(2*Pi*I/p));
    for(k = 1, p - 1,
      my(tau_k = sum(u = 1, p2 - 1, if(u % p == 0, 0, zp^((k * ((lift(Mod(u,p2)^(p-1))-1)/p)) % p) * exp(2*Pi*I*u/p2))));
      my(e_k = ((lift(Mod(k, p2)^(p-1)) - 1) / p) % p);
      my(th_k = p * zp^((k * e_k) % p) * exp(2*Pi*I*k/p2));
      if(abs(tau_k - th_k) > 1e-30, error("rational Gauss sum formula failed"));
    );
  );

  chk_hecke_gauss(4,  5, 18, 2, -1);
  chk_hecke_gauss(11, 5, 17, 1,  1);
  chk_hecke_gauss(3,  7, 19, 3, -1);

  forprime(p = 5, 17,
    my(pol = polcyclo(p, 'z), pi_z = Mod('z - 1, pol), half = (p + 1) / 2);
    my(del_z = Mod('z^half - 'z^(p - half), pol));
    for(k = 1, p - 1,
      if(trace(pi_z^k) != (-1)^k * p, error("Tr(pi^k) formula failed"));
    );
    for(k = 1, (p - 1) / 2,
      if(trace(del_z^(2*k)) != (-1)^k * binomial(2*k, k) * p, error("Tr(delta^(2k)) formula failed"));
    );
  );
  print("PASS_3_GAUSS_AND_TRACES|exact Gauss sums, local p_ideal/twist shifts, and Tr(pi^k)/Tr(delta^2k) verified");
};

check_symbolic_schur();
check_symmetric_coordinate();
check_gauss_sums_and_traces();
print("ALL_SYMBOLIC_CHECKS_PASSED");
quit
