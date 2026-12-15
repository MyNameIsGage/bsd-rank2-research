\\ Claude cross-audit of Season 2 Exp 6: independent arithmetic for ONE curve.
\\ Placeholders (filled by run_arith.py; points come from ellrank + saturation): AINVS, PTS, PRIME, TWIST_D (0 = none), PREC, AN_PATH, NMAX
default(parisizemax, "3G"); default(realprecision, 38);
E0 = ellinit(AINVS);
Em = ellminimalmodel(E0, &v);
print("KV minimal_same_disc=", Em.disc == E0.disc);
E = Em; pts = ellsaturation(E, ellrank(E)[4], 100);
print("KV rank_bounds=", ellrank(E)[1..2], "  pts=", pts);
print("KV on_curve=", vector(#pts, i, ellisoncurve(E, pts[i])));
G = ellglobalred(E); N = G[1];
p = PRIME;
print("KV N=", N); print("KV N_factor=", factor(N)); print("KV N_prime=", isprime(N));
print("KV tam=", G[3], "  local_data[p,f,cp]=", G[4]);
tor = elltors(E); print("KV tors=", tor[1], " ", tor[2]);
print("KV rootno=", ellrootno(E), " cinf=", if(E.disc > 0, 2, 1));
ap = ellap(E, p); print("KV ap=", ap, "  p_div_N=", N % p == 0, "  p_div_tam=", G[3] % p == 0);
print("KV p_div_apminus1=", (ap - 1) % p == 0, "  ordinary=", ap % p != 0);
om = E.omega[1]; print("KV omega1=", om);
cinf = if(E.disc > 0, 2, 1);
\\ isogeny class
Iso = ellisomat(E); Mi = Iso[2];
print("KV iso_size=", #Mi, "  iso_matrix=", Mi);
{ my(Lc = Iso[1]);
  print("KV iso_period_ratios_over_omega1=", vector(#Lc, i, my(Ei = ellminimalmodel(ellinit(Lc[i][1]))); round(Ei.omega[1] / om * 1000) / 1000), "  tams=", vector(#Lc, i, ellglobalred(ellminimalmodel(ellinit(Lc[i][1])))[3])); }
\\ twist family: E is the TWIST_D-twist of its twist-minimal curve Eb?
Db = ellminimaltwist(E, 1); Eb = ellminimalmodel(elltwist(E, Db)); Nb = ellglobalred(Eb)[1];
print("KV twistmin_fundamental_D=", Db, "  twistmin_conductor=", Nb, "  twistmin_ainvs=", vector(5, i, Eb[i]));
{ chk = 1; forprime(q = 2, 400, if (N % q == 0 || Nb % q == 0 || (TWIST_D != 0 && TWIST_D % q == 0), next); if (ellap(E,q) != kronecker(TWIST_D, q) * ellap(Eb, q), chk = 0)); }
print("KV is_TWIST_D_twist_of_twistmin(q<400)=", chk, "  (D=", TWIST_D, ")");
\\ analytic rank & Sha_an from BSD: L^(2)(1)/2 = Omega Reg Tam Sha / tor^2
L1 = lfun(E, 1); L1d = lfun(E, 1, 1); L2 = lfun(E, 1, 2) / 2;
print("KV L1=", L1, "  L1d=", L1d, "  L2/2=", L2);
H = ellheightmatrix(E, pts); Reg = matdet(H);
print("KV Reg=", Reg);
Om = cinf * om;
sha = L2 * tor[1]^2 / (Om * Reg * G[3]);
print("KV sha_an=", sha);
sha_r = round(sha); print("KV sha_an_round=", sha_r, "  dist=", abs(sha - sha_r));
\\ saturation of the supplied points at p (and small primes)
sat = ellsaturation(E, pts, 11);
print("KV sat_index_detect=", matsize(sat), "  Reg_sat=", matdet(ellheightmatrix(E, sat)), " ratio=", Reg / matdet(ellheightmatrix(E, sat)));
\\ p-adic data
r = polrootspadic(x^2 - ap*x + p, p, PREC);
alpha = 0; for (k = 1, #r, if (valuation(r[k], p) == 0, alpha = r[k]));
Lg = log(1 + p + O(p^(PREC + 1)));
{ if (ap % p != 0,
    eps = (1 - 1/alpha)^2;
    Rp = ellpadicregulator(E, p, PREC, pts); Rg = Rp / Lg^2;
    print("KV alpha_mod_p6=", lift(alpha + O(p^6)));
    print("KV v_eps=", valuation(eps, p), "  eps_mod_p6=", lift(eps + O(p^6)));
    print("KV v_Rgamma=", valuation(Rg, p), "  Rgamma_unit_part_mod_p6=", lift(Rg * p^(-valuation(Rg,p)) + O(p^6)));
    pred = G[3] * eps * sha_r * Rg / tor[1]^2;
    print("KV v_pred=", valuation(pred, p));
    for (k = 2, 5, print("KV pred_mod_p^", k, "=", lift(pred + O(p^k))));
    Rp2 = ellpadicregulator(E, p, PREC + 4, pts); print("KV Rgamma_prec_stable=", valuation(Rp2 - Rp, p) >= PREC - 2);
  ,
    Rp = ellpadicregulator(E, p, PREC, pts);
    print("KV ss_Rp=", Rp);
    print("KV ss_Rp_over_log2_valuations=", if(type(Rp) == "t_VEC", vector(#Rp, i, valuation(Rp[i] / Lg^2, p)), valuation(Rp / Lg^2, p)));
  ); }
\\ export a_n
an = ellan(E, NMAX);
f = AN_PATH;
CH = 1000000; k0 = 0;
while (k0 < NMAX, k1 = min(k0 + CH, NMAX); write(f, Vecsmall(an[k0+1 .. k1])); k0 = k1);
print("KV an_written=", NMAX);
quit
