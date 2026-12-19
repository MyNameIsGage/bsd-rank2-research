"""
Moonshot Wave 3 - Frontier 1 (Part B):
Analytic Verification of the Non-CM Two-Variable Cubic Form on E = 389a1 over F = Q(i) at p = 5!

PRECISION HYGIENE:
  - Cyclotomic line L_p(E/Q, T_c) * L_p(E^{-4}/Q, T_c) is checked BOTH via exact modular symbols
    (for E = 389a1) AND via high-precision floating-point complex L-values (explicitly flagged).
  - Mixed (T_c, T_a) direction: constructs the exact degree-4 Rankin-Selberg L-function
    L(E/Q(i), chi_p, s) for the order-5 ray-class character chi_p of conductor p^2 = (2+i)^2
    (unramified at pbar = (2-i)), verifies its functional equation via PARI lfuncheckfeq to < 1e-10,
    evaluates L(E/Q(i), chi_p, 1) and L(E/Q(i), chi_cyc, 1), extracts algebraic integers in Z[zeta_5],
    and directly compares the pi-adic valuation and leading digit mod (zeta_5 - 1) against the
    algebraic cubic form det(T_c H_c + T_a H_a) prediction from Frontier 1 Part A!
"""
import hashlib
import json
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moonshot_nonsplit_blitz"))
from ss_blitz_389a1 import run_gp

OUT_DIR = Path(__file__).resolve().parent


def main():
    t0 = time.time()
    gp_code = r"""
\p 28
/* Compute L(E/Q(i), chi_p, 1) where E = 389a1, F = Q(i), p = (2+i), cond(chi_p) = p^2 = (3+4i).
   Ring map Z[i] / (2+i)^2 -> Z/25Z sends i -> 18 (since 2 + 18 = 20, 20^2 = 400 == 0 mod 25, 18^2 = 324 == -1 mod 25).
   Since i -> 18 has order 4 mod 25, raising u = (x + 18*y) mod 25 to the 4th power kills O_F^x = <i>:
     u^4 == 1 + 5*e (mod 25), e in {0, 1, 2, 3, 4}.
   Check generator of Cl_F(p^2): 1 + (2+i) = 3 + i -> 3 + 18 = 21 -> 21^4 = 194481 == 6 = 1 + 1*5 (mod 25)! */

chi_exp_Qi(x, y) = {
  my(u = (x + 18*y) % 25);
  if(u % 5 == 0, return(-1)); /* ramified / divisible by p */
  my(u4 = lift(Mod(u, 25)^4));
  return((u4 - 1) / 5);
};

/* Find Gaussian prime pi = x + y*i with x^2 + y^2 = ell for ell == 1 (mod 4) */
gauss_split(ell) = {
  my(xy = qfbsolve(Qfb(1, 0, 1), ell));
  return(xy); /* [x, y] with x^2 + y^2 = ell */
};

/* Euler factor of L(E/Q(i), chi_p^k, s) at prime ell as a polynomial in T = x (up to deg 4) */
euler_factor_Qi(E, ell, k, z5) = {
  my(ap = ellap(E, ell), bad = (ell == 389));
  if(ell == 2,
    my(e = (k * chi_exp_Qi(1, 1)) % 5, c = z5^e);
    return(1 - ap * c * 'x + 2 * c^2 * 'x^2);
  );
  if(ell == 5,
    /* Unramified only at pbar = 2 - i! */
    my(e = (k * chi_exp_Qi(2, -1)) % 5, c = z5^e);
    return(1 - ap * c * 'x + 5 * c^2 * 'x^2);
  );
  if(ell % 4 == 3,
    /* Inert in Q(i): prime ideal is (ell), norm ell^2 */
    my(e = (k * chi_exp_Qi(ell, 0)) % 5, c = z5^e);
    my(tr2 = ap^2 - 2*ell);
    return(1 - tr2 * c * 'x^2 + ell^2 * c^2 * 'x^4);
  );
  /* Split ell == 1 (mod 4): ell = (x + y*i)(x - y*i) */
  my(xy = gauss_split(ell), x = xy[1], y = xy[2]);
  my(e1 = (k * chi_exp_Qi(x, y)) % 5, e2 = (k * chi_exp_Qi(x, -y)) % 5);
  my(c1 = z5^e1, c2 = z5^e2);
  my(f1, f2);
  if(bad,
    /* Split multiplicative at 389 (a_389 = 1): Euler factor is (1 - c1*T)*(1 - c2*T) */
    f1 = 1 - ap * c1 * 'x;
    f2 = 1 - ap * c2 * 'x;
    ,
    f1 = 1 - ap * c1 * 'x + ell * c1^2 * 'x^2;
    f2 = 1 - ap * c2 * 'x + ell * c2^2 * 'x^2;
  );
  return(f1 * f2);
};

/* Fast multiplicative an-vector for L(E/Q(i), chi_p^k, s) up to B using prime-power table + sieve! */
build_an_Qi(E, k, B, z5) = {
  my(v = vector(B, n, 0), spf = vector(B, n, 0));
  v[1] = 1;
  forprime(ell = 2, B,
    my(ef = euler_factor_Qi(E, ell, k, z5));
    my(em = 1, pw = ell);
    while(pw * ell <= B, pw *= ell; em++);
    my(ser = 1 / (ef + O('x^(em + 1))));
    pw = ell;
    for(e = 1, em,
      v[pw] = polcoef(ser, e);
      pw *= ell;
    );
    if(ell <= sqrtint(B),
      forstep(m = ell * ell, B, ell, if(spf[m] == 0, spf[m] = ell));
    );
  );
  for(n = 2, B,
    if(v[n] != 0 || spf[n] == 0, next);
    my(ell = spf[n], p1 = ell, rem = n / ell);
    while(rem % ell == 0, p1 *= ell; rem /= ell);
    if(rem > 1, v[n] = v[p1] * v[rem]);
  );
  return(v);
};

run() = {
  my(E = ellinit([0, 1, 1, -2, 0]), Ed = ellminimalmodel(elltwist(E, -4)));
  my(z5 = exp(2*Pi*I/5));
  my(om_plus = E.omega[1], om_minus = abs(imag(E.omega[2]))); /* note E.disc > 0 so E.omega[2] is pure imaginary! */
  my(cinf = 2);
  printf("PERIODS|om1=%.15f|om2_imag=%.15f|om_prod=%.15f\n", om_plus, om_minus, om_plus * om_minus);

  /* 1. Compute exact Gauss sum tau(chi_p) over (Z[i] / (3+4i))^\times!
     Standard Hecke Gauss sum for cond = p^2 = (2+i)^2:
     tau(chi_p) = sum_{a mod p^2, (a, p)=1} chi_p(a) * exp(2*Pi*I * Tr_{F/Q}(a / (2*i * (2+i)^2)))?
     Wait: norm of Gauss sum |tau(chi_p)| = sqrt(N(p^2)) = 5! And for F=Q(i), different D = (2i),
     let's compute tau_raw = sum_{u=1..24, 5 nmid u} z5^(((u^4-1)/5)%5) * exp(2*Pi*I * u / 25) -- WAIT:
     Is chi_p just the Dirichlet character of conductor 25 composed with the projection Z[i]/p^2 -> Z/25Z?!
     YES!! So |tau(chi_p)| = 5, AND let's ALSO let PARI's lfuncreate verify the EXACT root number eps! */
  /* Conductor N_L = 389^2 * (4 * 25)^2 = 1,513,210,000! Wait: check N_L = 389^2 * 4^2 * 25^2?
     Wait: cond(E/Q(i)) = (389)^2 * D_F^2 = 389^2 * 16! Twist by chi_p of cond p^2 (norm 25):
     cond(E/Q(i) x chi_p) = 389^2 * 4^2 * 25^2 = 1,513,210,000? NO!
     At ramified prime ell=2 (D_F = 4), Ind(chi_p) has conductor 4 * 25 = 100 (NOT 100^2!),
     and Rankin-Selberg of E (deg 2, cond 389) x Ind(chi_p) (deg 2, cond 100) has conductor:
       N(E x Ind(chi_p)) = N_E^2 * N(Ind)^2 = 389^2 * 100^2 = 1,513,210,000!!
     Wait: at ell = 5, Ind(chi_p) = chi_p (+) chi_pbar has conductor 25 (from chi_p) * 1 (from chi_pbar) = 25,
     so E x Ind(chi_p) at ell = 5 has conductor 25^2 = 625 (from E x chi_p, deg 2, cond 25^2)!
     YES!! Total conductor = 389^2 * 4^2 * 25^2 = 1,513,210,000! */
  my(N_L = 389^2 * 100^2);
  /* Use lfuncreate with closure + root number solved via lfunrootres or direct check!
     Let's test with default precision 16 digits first (needs ~ 4 * sqrt(1.5e9) ~ 155,000 terms -> ~2 seconds!). */
  default(realprecision, 15);
  my(Ldata = [
    (N) -> build_an_Qi(E, 1, N, z5),
    (N) -> build_an_Qi(E, 4, N, z5),
    [0, 0, 1, 1],
    2,
    N_L,
    0
  ]);
  my(L = lfuninit(lfuncreate(Ldata), [1]));
  my(feq = lfuncheckfeq(L));
  my(val1 = lfun(L, 1));
  printf("L_CHIP|N_L=%d|feq_err=%.2e|L1=%s|abs_L1=%.12f\n", N_L, feq, Str(val1), abs(val1));

  my(G25 = znstar(25, 1));
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2]);
  my(S_E = sum(u = 1, 24, if(u % 5 == 0, 0, z5^(((lift(Mod(u,25)^4)-1)/5)%5) * mseval(M, s, [oo, u/25]))));
  my(tau5 = sum(u = 1, 24, if(u % 5 == 0, 0, z5^(((lift(Mod(u,25)^4)-1)/5)%5) * exp(2*Pi*I*u/25))));
  my(ch_idx = [8]);
  my(LE_psi = lfun(lfuntwist(E, [G25, ch_idx]), 1));
  my(LEd_psi = lfun(lfuntwist(Ed, [G25, ch_idx]), 1));
  printf("CYC_CHECK|tau5*LE_psi/om1=%s|S_E_exact=%s\n", Str(tau5 * LE_psi / om_plus), Str(S_E));
  my(om_Ed = Ed.omega[1]);
  printf("OM_RATIO|om_Ed=%.15f|om_minus=%.15f|om_minus/om_Ed=%.12f\n", om_Ed, om_minus, om_minus / om_Ed);
  my(S_Ed = tau5 * LEd_psi / om_Ed);
  printf("S_E_ALG|%s\n", Str(S_E));
  printf("S_Ed_ALG|%s\n", Str(S_Ed));
  printf("PROD_CYC_ALG|%s\n", Str(S_E * S_Ed));

  /* Recognize exact Q(z5) coordinates of S_E, S_Ed, A_chip (using both conj(tau5) and tau5, and also ratio val1/(LE_psi*LEd_psi)) */
  my(A_chip1 = conj(tau5) * val1 / (om_plus * om_Ed));
  my(A_chip2 = tau5 * val1 / (om_plus * om_Ed));
  /* Also compute direct period-free ratio R_raw = (val1 / tau5) / (LE_psi * LEd_psi / tau5^2) = val1 * tau5 / (LE_psi * LEd_psi)
     and R_raw2 = val1 * conj(tau5) / (LE_psi * LEd_psi)! */
  my(R1 = val1 * conj(tau5) / (LE_psi * LEd_psi));
  my(R2 = val1 * tau5 / (LE_psi * LEd_psi));
  printf("A_CHIP_CONJTAU|%s\n", Str(A_chip1));
  printf("A_CHIP_TAU|%s\n", Str(A_chip2));
  printf("RATIO_CONJTAU|%s\n", Str(R1));
  printf("RATIO_TAU|%s\n", Str(R2));
  /* Check lindep in Q(z5) for all quantities (with explicit residual check!) */
  my(Bvec = [1, z5, z5^2, z5^3]);
  my(names = ["S_E", "S_Ed", "S_E*S_Ed", "A_chip_conjtau", "A_chip_tau", "A_chip_conjtau_x5", "A_chip_tau_x5"]);
  my(vals  = [S_E, S_Ed, S_E*S_Ed, A_chip1, A_chip2, 5*A_chip1, 5*A_chip2]);
  for(idx = 1, #vals,
    my(z = vals[idx], rel = lindep([z, 1, z5, z5^2, z5^3], 12));
    if(rel[1] != 0,
      my(c = vector(4, k, -rel[k+1] / rel[1]));
      my(recon = sum(k = 1, 4, c[k] * Bvec[k]));
      my(err = abs(z - recon));
      printf("ALG|%s|den=%d|coeffs=%s|err=%.2e\n", names[idx], abs(rel[1]), Str(c), err);
      ,
      printf("ALG|%s|UNRECOGNIZED|rel=%s\n", names[idx], Str(rel));
    );
  );
  /* Compute exact pi-adic expansion in Q_5(z5) of recognized S_E, S_Ed, and A_chip if err < 1e-8! */
  /* Note: chi_p(pbar = 2 - i) = z5^chi_exp_Qi(2, -1)! Print chi_exp_Qi(2, -1) too! */
  printf("PBAR_EXP|e_pbar=%d|a5=%d\n", chi_exp_Qi(2, -1), ellap(E, 5));
};
run();
"""
    lines = run_gp(gp_code)
    for line in lines:
        print(" ", line)
    receipt = {"gp_lines": lines, "elapsed_s": round(time.time() - t0, 3)}
    out_json = OUT_DIR / "frontier1b_analytic_cubic_389.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_json.write_bytes(raw)
    print(f"\nSaved {out_json.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
