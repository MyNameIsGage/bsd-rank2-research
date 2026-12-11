\\ RC-4: audit of the rank-3 depth-2 lemma and the raw-moment formula for c_3 (synthesis/rank3_c3_lemma.md) on 5077a1.
\\
\\ Paper conventions (paper/sha389_p16231.tex, Sec. 3): s(x) = plus modular symbol of the path oo -> x divided by Omega_0
\\ (real period of the identity component; Delta > 0, so Omega_E = 2 Omega_0);
\\   mu(b + p^k Z_p) = (alpha^-k s(b/p^k) - alpha^(-k-1) s(b/p^(k-1)))/2,   l(x) = log_p(x/omega(x))/log_p(1+p),
\\   c_j = int_{Z_p^x} binom(l(x), j) dmu(x).
\\ We compute c_3 mod p^2 four ways at p = 7, 11 (and c_0..c_2 by brute force):
\\  (A) brute force: Riemann sum over b mod p^3 (l is constant mod p^2 on depth-3 discs);
\\  (B) depth-2 lemma:  sum_{b mod p^2} [ F3(l(b)) mu(b + p^2 Z_p) + p alpha^-3/(2b) F3'(l(b)) S_b ],
\\      F3(y) = y(y-1)(y-2)/6, F3'(y) = (3y^2 - 6y + 2)/6, S_b = sum_t t s((b/p^2 + t)/p);
\\      and the same sum over half the parents (b and -b paired), doubled;
\\  (C) raw moments: c_3 == (M3 - 3 M2 + 2 M1)/12 with M_k = int l^k dmu', mu' = 2 mu;
\\  (D) PARI mspadicseries (overconvergent modular symbols, moment precision 4 at p = 7, 3 at p = 11: c_3 mod p^3 resp. p^2),\n\\      halved (Omega_0 -> Omega_E), as in prime16231/external_checks.gp.
\\ The scale of s is pinned independently: s = phi (PARI's msfromell plus symbol) is checked against the Birch twist formula
\\   sum_{a mod D} chi_D(a) x^+(a/D) = +- sqrt(D) L(E_D, 1)   (x^+ in units of Omega_0)   on a rank-0 real quadratic twist.
default(parisizemax, 8000000000);
E = ellinit([0,0,1,-7,6]);
[M, phi] = msfromell(E, 1);
s(x) = mseval(M, phi, [oo, x]);
Om0 = E.omega[1];  \\ real period of the identity component (Delta > 0: rectangular lattice)
print("PARI/GP ", version(), "   5077a1   Delta = ", E.disc, " > 0, Omega_E = 2*Omega_0, Omega_0 = ", Om0);

\\ ---- (0) scale of s via a rank-0 real quadratic twist
{my(found = 0); forstep(D = 5, 400, 1, if(!isfundamental(D) || gcd(D, 5077) > 1, next);
  my(ED = ellinit(elltwist(E, D)), LD = lfun(ED, 1), sm);
  if(abs(LD) < 1e-10, next);
  sm = sum(a = 1, D - 1, kronecker(D, a) * s(a / D));
  print("(0) twist D = ", D, ": L(E_D,1) = ", LD, "   sum chi(a) s(a/D) = ", sm, "   ratio to sqrt(D) L(E_D,1)/Omega_0 = ",
        sm / (sqrt(D) * LD / Om0));
  found++; if(found == 2, break));}

\\ ---- helpers
{setup(p, K) = my(ap = ellap(E, p), al);
  al = select(z -> valuation(z, p) == 0, polrootspadic('x^2 - ap*'x + p, p, K))[1];
  [ap, al];}
\\ l(b) as a p-adic number with precision ~K-1
ell(b, p, K) = log(b + O(p^K)) / log(1 + p + O(p^K));
mu(b, k, p, al) = (al^(-k) * s(b / p^k) - al^(-k-1) * s(b / p^(k-1))) / 2;
F3(y) = y*(y-1)*(y-2)/6;
dF3(y) = (3*y^2 - 6*y + 2)/6;
modp2(z, p) = lift(Mod(truncate(z + O(p^2)), p^2));   \\ residue of a p-adic integer mod p^2

{foreach([7, 11, 13], p,
  my(K = 8, st = setup(p, K), ap = st[1], al = st[2], c = vector(4), A3, B3, B3half, C3, Dser, Dc, mom = vector(3), t0 = getabstime());
  print("\n=== p = ", p, "  a_p = ", ap, "  alpha mod p^2 = ", modp2(al, p), "  (ordinary, m = ", p + 1 - ap, ")");
  \\ (A) brute force depth 3: c_0..c_3 and raw moments
  for(b = 1, p^3 - 1, if(b % p == 0, next);
    my(y = ell(b, p, K), w = mu(b, 3, p, al));
    c[1] += w; c[2] += y*w; c[3] += y*(y-1)/2*w; c[4] += F3(y)*w;
    for(k = 1, 3, mom[k] += 2*y^k*w));
  A3 = c[4];
  print("(A) brute force (depth 3):  c_0, c_1, c_2, c_3 mod p^2 = ", vector(4, j, modp2(c[j], p)));
  \\ (B) depth-2 lemma
  B3 = 0; B3half = 0; Bconst = 0; Blin = 0; Bwrong = 0; npar = 0; okpar = 0; okpair = 0; okrep = 0; nlin0 = 0;
  my(rhs = (bb) -> my(y = ell(bb, p, K), Sb = sum(t = 0, p - 1, t * s((bb + p^2*t) / p^3)));
                   [F3(y) * mu(bb, 2, p, al), p * al^(-3) / (2*bb) * dF3(y) * Sb, p * al^(-3) / (2*bb) * (y - 1/2) * Sb]);
  for(b = 1, p^2 - 1, if(b % p == 0, next);
    my(r = rhs(b), term = r[1] + r[2], lhs, rm, rr);
    B3 += term; Bconst += r[1]; Blin += r[2]; Bwrong += r[1] + r[3]; if(b < p^2 / 2, B3half += term);
    \\ per-parent: lemma RHS vs the depth-3 integral over b + p^2 Z_p
    lhs = sum(t = 0, p - 1, F3(ell(b + p^2*t, p, K)) * mu(b + p^2*t, 3, p, al));
    npar++; okpar += (modp2(lhs, p) == modp2(term, p)); nlin0 += (modp2(r[2], p) == 0);
    \\ per-parent pairing: term(b) == term(p^2 - b);  representative invariance: RHS(b) == RHS(b + p^2)
    rm = rhs(p^2 - b); okpair += (modp2(rm[1] + rm[2], p) == modp2(term, p));
    rr = rhs(b + p^2); okrep += (modp2(rr[1] + rr[2], p) == modp2(term, p)));
  print("(B) depth-2 lemma:          c_3 mod p^2 = ", modp2(B3, p), "    paired half-sum x 2 = ", modp2(2*B3half, p));
  print("    constant-term total = ", modp2(Bconst, p), "   linear-term total = ", modp2(Blin, p), " = ", modp2(Blin, p)/p, " p   (linear term nonzero at ",
        npar - nlin0, "/", npar, " parents)");
  print("    per parent: lemma == depth-3 integral over b + p^2 Z_p at ", okpar, "/", npar, ";  term(b) == term(p^2-b) at ", okpair, "/", npar,
        ";  RHS(b) == RHS(b+p^2) at ", okrep, "/", npar);
  print("    negative control: same sum with the rank-2 linear weight (y - 1/2) instead of F3'(y): ", modp2(Bwrong, p), if(modp2(Bwrong,p) != modp2(B3,p), "  (differs, as it must)", "  (DOES NOT DIFFER)"));
  \\ (C) raw moments
  C3 = (mom[3] - 3*mom[2] + 2*mom[1]) / 12;
  print("(C) raw moments:            M1, M2, M3 mod p^2 = ", vector(3, k, modp2(mom[k], p)), "   (M3 - 3 M2 + 2 M1)/12 = ", modp2(C3, p));
  \\ (D) PARI overconvergent
  if(p == 13,
    print("(D) not attempted at p = 13 (PARI overconvergent symbols already needed ~8 GB at p = 11)");
    print("    agreement c_3:  A==B ", modp2(A3,p) == modp2(B3,p), "   A==C ", modp2(A3,p) == modp2(C3,p), "   pairing B==2*half ", modp2(B3,p) == modp2(2*B3half,p),
          "   c_0=c_1=c_2=0 (A): ", vector(3, j, modp2(c[j],p)) == [0,0,0]),
    Dser = truncate(mspadicseries(mspadicmoments(mspadicinit(M, p, if(p == 7, 4, 3)), phi)));
    Dc = vector(5, j, polcoef(Dser, j - 1) / 2);
    print("(D) mspadicseries / 2:      c_0..c_4 mod p^2 = ", vector(5, j, modp2(Dc[j], p)));
    print("    agreement c_3:  A==B ", modp2(A3,p) == modp2(B3,p), "   A==C ", modp2(A3,p) == modp2(C3,p), "   A==D ", modp2(A3,p) == modp2(Dc[4],p),
          "   pairing B==2*half ", modp2(B3,p) == modp2(2*B3half,p), "   c_0=c_1=c_2=0 (A and D): ",
          vector(3, j, modp2(c[j],p)) == [0,0,0] && vector(3, j, modp2(Dc[j],p)) == [0,0,0]);
  );
  \\ p-adic BSD consistency at small p: c_3 vs (1 - 1/alpha)^2 R_gamma * #Sha_an * Tam / tors^2  (all factors 1 here)
  my(L = log(1 + p + O(p^K)), Rg = ellpadicregulator(E, p, K, [[-2,3],[-1,3],[0,2]]) / L^3, pred = (1 - 1/al)^2 * Rg);
  print("    p-adic BSD check: v(R_gamma) = ", valuation(Rg, p), "   (1-1/alpha)^2 R_gamma mod p^2 = ", modp2(pred, p),
        "   c_3 / that = ", if(valuation(pred,p) == valuation(A3,p), lift(Mod(truncate(A3/p^valuation(A3,p) + O(p)),p) / Mod(truncate(pred/p^valuation(pred,p) + O(p)), p)), "valuations differ"),
        " (mod p)   ", (getabstime() - t0)\1000, " s"));}
quit;
