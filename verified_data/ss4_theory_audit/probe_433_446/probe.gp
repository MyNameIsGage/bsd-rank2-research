/* SS-4 exploratory probe (<= 90 s). Hypothesis H: at a good supersingular p >= 5 of a rank-2 curve,
     c2_full^+  ==  -(Tam*#Sha/tors^2) * R_{gamma,omega}   (mod p),
   where c2_full^+ is the T^2 coefficient of Pollack's L_p^+ (full real period Omega_E = c_inf * least real period),
   computed Manin-side from theta_1 alone, and R_gamma = ellpadicregulator(E,p,.,saturated generators) / log_p(1+p)^2.
   Derivation (a_p = 0): (1-F/p)^-2 (c2+/p, -c2-/p) tors^2/Tam = Sha*R_gamma, F=[0,-p;1,0]  =>
     c2+ = p*[(1-1/p) R_omega + 2 R_phi]*Tam*Sha/tors^2  ==  -R_omega*Tam*Sha/tors^2 mod p (R p-integral).
   Falsifier: a mismatch at any (curve, p), or a non-integral kappa below.
   Period calibration kappa = (msfromell symbol)/(Omega_E-normalized symbol) is measured, not assumed, by
   the Birch twist formula: sum_a chi_D(a) lambda_E(a/D) = sqrt(D) L(E_D,1)/Omega_E for D > 0, gcd(D,N)=1,
   with Omega_E = ellbsd(E)*tors^2/Tam (PARI's real period incl. c_inf). 389a1 at 107 is the control
   (expected kappa = 2, c2_conn^+ = 21, c2_full^+ = 64). */
default(parisizemax, 2000000000);
C = [["389a1",[0,1,1,-2,0],[107],[[0,-1],[1,0]]], ["433a1",[1,0,0,0,1],[89,191],[[0,1],[-1,0]]], ["446d1",[1,-1,0,-4,4],[19,61],[[2,0],[1,0]]]];
/* generators: saturated ellrank output, see gens.log (real BSD ratio 1 for each curve) */
lam(W, x) = mseval(W[1], W[2], [oo, x]);
kappa(E, W) =
{
  my(N = ellglobalred(E)[1], tam = ellglobalred(E)[3], tors = elltors(E)[1], Om = ellbsd(E)*tors^2/tam, D, S, L);
  forstep (d = 5, 400, 1,
    if (!isfundamental(d) || gcd(d, N) != 1 || kronecker(d, -N) != 1, next);
    L = lfun(ellinit(elltwist(E, d)), 1);
    if (abs(L) < 1e-10, next);
    D = d; break);
  S = sum(a = 1, D, kronecker(D, a) * lam(W, a/D));
  [D, S, S / (sqrt(D) * L / Om)];
}
c2theta1(W, p) =  /* c_k^+ == -sum_j binom(j,k) hist[j] (mod p), theta_1 = -L^+ mod omega_1 */
{
  my(q = p^2, hist = vector(p), j, s);
  for (a = 1, q - 1, if (a % p == 0, next);
    j = (lift(Mod(a, q)^(1 - p)) - 1) / p;           /* <a> = (1+p)^j mod p^2 */
    hist[j + 1] += lam(W, a/q));
  s = vector(3, k, -sum(jj = 0, p - 1, binomial(jj, k - 1) * hist[jj + 1]));
  [s[1], Mod(s[2], p), Mod(s[3], p)];                 /* c0 exact, c1 and c2 mod p */
}
{
for (i = 1, #C,
  my(E = ellinit(C[i][2]), W = msfromell(E, 1), gr = ellglobalred(E), tam = gr[3], tors = elltors(E)[1],
     cinf = if (E.disc > 0, 2, 1), K = kappa(E, W), kap = bestappr(real(K[3]), 1000), t0 = getwalltime());
  print(C[i][1], ": N=", gr[1], " c_inf=", cinf, " Tam=", tam, " tors=", tors,
        " | twist D=", K[1], " kappa=", kap, " (float ", real(K[3]), ")");
  for (k = 1, #C[i][3],
    my(p = C[i][3][k], c, R, h, Rg, c2full, pred, ok);
    if (ellap(E, p) != 0, error("not supersingular"));
    c = c2theta1(W, p);
    R = ellpadicregulator(E, p, 6, C[i][4]);
    h = log(1 + p + O(p^8));
    Rg = R / h^2;
    c2full = c[3] / kap;
    pred = Mod(-tam / tors^2 * truncate(Rg[1]), p);
    ok = (c2full == pred);
    print("  p=", p, " c0=", c[1], " c1=", lift(c[2]), " c2_conn^+=", lift(c[3]),
          " c2_full^+=", lift(c2full), " | v(R_g,om)=", valuation(Rg[1], p), " v(R_g,phi)=", valuation(Rg[2], p),
          " R_g,om mod p=", lift(Mod(truncate(Rg[1]), p)), " pred=-Tam*R_g,om=", lift(pred),
          " H:", if (ok, "HOLDS", "FAILS"), " ms=", getwalltime() - t0)));
}
quit
