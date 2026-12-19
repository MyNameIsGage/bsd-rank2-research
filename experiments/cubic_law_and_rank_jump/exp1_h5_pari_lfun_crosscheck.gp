/*
 * Task 0 Gate Audit: Standalone Native PARI/GP Character-Identity & lfun Cross-Check
 * for E = 389a1 and E = 571b1 over F = Q(sqrt(-19)) at the single-prime ray-class
 * character chi_{p_5}^k (conductor p_5^2, norm 25, k = 1, 2, 3, 4).
 *
 * Strictly native PARI/GP implementation (zero code copied from Python or Codex):
 *   1. Builds chi_{p_5} directly from bnrinit(bnfinit(y^2 - y + 5), idealpow(F, p5, 2), 1).
 *   2. Proves bnrconductor == p5^2 (ideal norm 25) and verifies all four character-identity
 *      fingerprints on BOTH 389a1 and 571b1 (and contrasts explicitly with chi_{anti,5}^k).
 *   3. Passes a multiplicative Rankin-Selberg Dirichlet-coefficient closure n -> a_n(E/F, chi^k)
 *      built directly from ellan(E, n) and lfunan([bnr, chi^k], n) into lfuncreate with
 *      root number OMITTED (eno = 0) so PARI numerically recovers the complex root number
 *      independently of our Gauss-sum formula, runs lfuncheckfeq, and evaluates L(1) and L'(1)
 *      to 38+ decimal digits on BOTH 389a1 and 571b1.
 */

default(parisizemax, "8G");
\p 38

rs_an_vec(E, N_E, bnr_obj, chi_k, B) = {
  my(aE = ellan(E, B));
  my(bH = lfunan([bnr_obj, chi_k], B));
  my(res = vector(B, n, aE[n] * bH[n]));
  my(dmax = sqrtint(B));
  my(psi25 = vector(25, u, if(u % 5 == 0, 0, exp(2*Pi*I * chareval(bnr_obj, chi_k, u)))));
  for(d = 2, dmax,
    if(d % 5 == 0 || d % 19 == 0 || d % N_E == 0, next);
    my(kr = kronecker(-19, d));
    my(fac_d = d * kr * psi25[d % 25]);
    my(d2 = d * d);
    my(mmax = B \ d2);
    for(m = 1, mmax,
      my(tm = aE[m] * bH[m]);
      if(tm != 0, res[m * d2] += fac_d * tm);
    );
  );
  res;
};

verify_euler_match(F, bnr_obj, pbar5, E, N_E, chi_k, an_vec) = {
  forprime(ell = 2, 200,
    my(ap = ellap(E, ell));
    my(exp_al = 0);
    if(ell == 5,
      exp_al = ap * exp(2*Pi*I * chareval(bnr_obj, chi_k, pbar5));
    , ell == 19,
      my(p19 = idealfactor(F, 19)[1, 1]);
      exp_al = ap * exp(2*Pi*I * chareval(bnr_obj, chi_k, p19));
    , kronecker(-19, ell) == -1,
      exp_al = 0;
    ,
      my(ff = idealfactor(F, ell));
      my(c1 = exp(2*Pi*I * chareval(bnr_obj, chi_k, ff[1, 1])));
      my(c2 = exp(2*Pi*I * chareval(bnr_obj, chi_k, ff[2, 1])));
      exp_al = ap * (c1 + c2);
    );
    if(abs(an_vec[ell] - exp_al) > 1e-30,
      error(Str("Euler mismatch at ell=", ell, ": got ", an_vec[ell], " vs ", exp_al));
    );
  );
  1;
};

run_audit() = {
  my(t0 = getabstime());
  my(F = bnfinit(y^2 - y + 5));
  my(fac5 = idealfactor(F, 5));
  my(p5 = 0, pbar5 = 0);
  for(i = 1, 2,
    if(idealval(F, y, fac5[i, 1]) > 0, p5 = fac5[i, 1], pbar5 = fac5[i, 1]);
  );
  if(p5 == 0 || pbar5 == 0, error("Failed to split 5 in F = Q(sqrt(-19))"));

  my(p5_sq = idealpow(F, p5, 2));
  my(bnr = bnrinit(F, p5_sq, 1));
  printf("BNR_P5_SQ|cyc=%s|idealnorm_mod=%d\n", Str(bnr.cyc), idealnorm(F, p5_sq));

  /* Locate chi_{p_5} with psi_5(1 + 5) = zeta_5^4 (exp = 4/5) */
  my(chi_base = 0);
  for(c = 1, bnr.cyc[1] - 1,
    if((5 * c) % bnr.cyc[1] != 0, next);
    if(chareval(bnr, [c], 1 + 5) == 4/5, chi_base = [c]; break);
  );
  if(chi_base == 0, error("Failed to locate chi_{p_5}"));

  /* Exact conductor proof [PROVED] */
  my(cond_info = bnrconductor(bnr, chi_base));
  my(cond_ideal = cond_info[1]);
  my(cond_norm = idealnorm(F, cond_ideal));
  if(cond_ideal != p5_sq || cond_norm != 25, error("Conductor is NOT p5^2!"));
  printf("CONDUCTOR_PROVED|chi_base=%s|cond_eq_p5_sq=%d|cond_norm=%d\n",
         Str(chi_base), cond_ideal == p5_sq, cond_norm);

  my(ev_pbar = chareval(bnr, chi_base, pbar5));
  printf("CHI_PBAR5|chareval=%s|zeta5_exp=%d\n", Str(ev_pbar), numerator(ev_pbar * 5));
  if(ev_pbar != 1/5, error("Expected chi_{p_5}(pbar_5) = zeta_5^1"));

  /* Contrast with anticyclotomic character chi_{anti,5} on bnr25 */
  my(bnr25 = bnrinit(F, 25, 1));
  my(chi_anti = 0);
  for(c1 = 0, bnr25.cyc[1] - 1,
    for(c2 = 0, bnr25.cyc[2] - 1,
      if((5*c1) % bnr25.cyc[1] != 0 || (5*c2) % bnr25.cyc[2] != 0, next);
      if(c1 == 0 && c2 == 0, next);
      if(chareval(bnr25, [c1, c2], 1 + 5) == 0 && idealnorm(F, bnrconductor(bnr25, [c1, c2])[1]) == 625,
        chi_anti = [c1, c2]; break(2);
      );
    );
  );
  printf("CONTRAST_ANTI|bnr25_cyc=%s|chi_anti=%s|cond_norm=%d|a5_hecke=%s\n",
         Str(bnr25.cyc), Str(chi_anti), idealnorm(F, bnrconductor(bnr25, chi_anti)[1]),
         Str(lfunan([bnr25, chi_anti], 5)[5]));

  /* Check Codex conjugate-prime character chi_{pbar_5}^{-1} = tau * chi_{p_5}^4 */
  my(bnr_pb = bnrinit(F, idealpow(F, pbar5, 2), 1));
  my(chi_codex = 0);
  for(c = 1, bnr_pb.cyc[1] - 1,
    if((5 * c) % bnr_pb.cyc[1] != 0, next);
    if(chareval(bnr_pb, [c], 1 + 5) == 1/5, chi_codex = [c]; break);
  );
  my(b_sp4 = lfunan([bnr, [(4 * chi_base[1]) % bnr.cyc[1]]], 500));
  my(b_cdx = lfunan([bnr_pb, chi_codex], 500));
  my(max_tau_diff = vecmax(vector(500, n, abs(b_sp4[n] - b_cdx[n]))));
  printf("CODEX_TAU_EQUIV|chi_codex=%s|cond_norm=%d|max_an_diff_vs_chi_p5_pow4_500=%.3e\n",
         Str(chi_codex), idealnorm(F, bnrconductor(bnr_pb, chi_codex)[1]), max_tau_diff);
  if(max_tau_diff > 1e-35, error("Codex tau-conjugate identity check failed!"));

  my(curves = [
    ["389a1", [0, 1, 1, -2, 0], 389, [9, 13, 37, 41]],
    ["571b1", [0, 1, 1, -4, 2], 571, [39, 23, 27, 11]]
  ]);

  for(ci = 1, #curves,
    my(cname = curves[ci][1], ainvs = curves[ci][2], N_E = curves[ci][3], phases50 = curves[ci][4]);
    my(E = ellinit(ainvs));
    my(sqrt_NL = N_E * 19 * 25);
    my(N_L = sqrt_NL^2);
    my(ap5 = ellap(E, 5));
    printf("\n=== CURVE %s (N_E=%d, a_5=%d, sqrt(N_L)=%d, N_L=%d) ===\n",
           cname, N_E, ap5, sqrt_NL, N_L);

    for(k = 1, 4,
      my(t_k = getabstime());
      my(chi_k = [(k * chi_base[1]) % bnr.cyc[1]]);
      my(small_an = rs_an_vec(E, N_E, bnr, chi_k, 200));
      verify_euler_match(F, bnr, pbar5, E, N_E, chi_k, small_an);
      my(a5_val = small_an[5]);
      my(z5k = exp(2*Pi*I*k/5));
      if(abs(a5_val - ap5 * z5k) > 1e-30, error("a_5 fingerprint mismatch!"));
      if(abs(imag(a5_val)) < 1e-5, error("Expected non-real a_5!"));

      /* Pass multiplicative closure n -> rs_an_vec(..., n) with eno = 0 so PARI recovers root number numerically! */
      my(L_unk = lfuncreate([(B)->rs_an_vec(E, N_E, bnr, chi_k, B), 1, [0, 0, 1, 1], 2, N_L, 0]));
      my(L_init = lfuninit(L_unk, [1], 1));
      my(w_rec = L_init[2][6]);
      my(w_exact = exp(2*Pi*I * phases50[k] / 50));
      my(w_err = abs(w_rec - w_exact));
      my(feq_bits = lfuncheckfeq(L_init));
      my(L1 = lfun(L_init, 1));
      my(Lp1 = lfun(L_init, 1, 1));

      printf("AUDIT|%s|k=%d|phase=%d/50|a5_re=%.6f|a5_im=%.6f|w_rec_err=%.3e|feq_bits=%d|abs_L1=%.3e|Lp1_re=%.38f|Lp1_im=%.38f|abs_Lp1=%.38f|ms=%d\n",
             cname, k, phases50[k], real(a5_val), imag(a5_val), w_err, feq_bits,
             abs(L1), real(Lp1), imag(Lp1), abs(Lp1), getabstime() - t_k);

      if(w_err > 1e-30, error(Str("Root number recovery mismatch on ", cname, " k=", k)));
      if(feq_bits > -100, error(Str("lfuncheckfeq precision too low: ", feq_bits)));
      if(abs(L1) > 1e-35, error(Str("L(1) did not vanish to 35+ digits: ", abs(L1))));
    );
  );
  printf("\nTASK0_PARI_CROSSCHECK_ALL_PASS|elapsed_ms=%d\n", getabstime() - t0);
};

run_audit();
quit;
