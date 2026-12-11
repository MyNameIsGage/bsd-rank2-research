\\ RC-5: pin the c_3 normalization on each new curve before handing a target to the engine.
\\ S = x^+/Omega_E is taken as  phi / k_inf  with phi = msfromell(E,1) symbol and k_inf = #components of E(R) (2 if Delta > 0, else 1),
\\ mu(b + p^k Z_p) = alpha^-k S(b/p^k) - alpha^-(k+1) S(b/p^(k-1))  (paper's measure; for 5077a1 this is (.)/2 with s = phi).
\\ Check at the first three good ordinary non-anomalous p >= 7:  brute-force c_3 mod p^2  vs  (1-1/alpha)^2 R_gamma Tam / tors^2
\\ (#Sha_an = 1 for all four curves, curves.log). Also: c_0 = c_1 = c_2 = 0, and the Birch twist ratio of phi to sqrt(D) L(E_D,1)/omega_1.
default(parisizemax, 4000000000);
{CURVES = [["11197a1", [1,-1,1,-6,0],   [[0,0],[-1,2],[-2,1]]],
           ["11642a1", [1,-1,0,-16,28], [[2,-2],[3,-2],[4,2]]],
           ["12279a1", [0,-1,1,-10,12], [[1,1],[4,-5],[-2,-5]]],
           ["13766a1", [1,0,1,-23,42],  [[3,-4],[-1,-8],[2,-4]]]];}
modp2(z,p) = lift(Mod(truncate(z + O(p^2)), p^2));
{foreach(CURVES, cv, my(E = ellinit(cv[2]), M, phi, kinf = if(E.disc > 0, 2, 1), N = ellglobalred(E)[1], tam = ellglobalred(E)[3], tors = elltors(E)[1], np = 0, ok = 1);
  [M, phi] = msfromell(E, 1);
  my(S = (x) -> mseval(M, phi, [oo, x]) / kinf);
  print("=== ", cv[1], "  Delta ", if(E.disc > 0, "> 0", "< 0"), "  k_inf = ", kinf, "  Tam = ", tam, "  tors = ", tors);
  \\ twist ratios
  my(cnt = 0); forstep(D = 5, 200, 1, if(!isfundamental(D) || gcd(D, N) != 1 || cnt >= 2, next);
    my(ED = ellinit(elltwist(E, D)), LD = lfun(ED, 1)); if(abs(LD) < 1e-20, next); cnt++;
    print("  twist D = ", D, ": sum chi(a) phi(a/D) = ", sum(a = 1, D - 1, kronecker(D, a) * mseval(M, phi, [oo, a/D])),
          "   ratio to sqrt(D) L(E_D,1)/omega_1 = ", sum(a = 1, D - 1, kronecker(D, a) * mseval(M, phi, [oo, a/D])) / (sqrt(D) * LD / E.omega[1])));
  forprime(p = 7, 60, if(np >= 3, break); if(N % p == 0, next); my(ap = ellap(E, p)); if(ap % p == 0 || (p + 1 - ap) % p == 0, next); np++;
    my(K = 8, al = select(z -> valuation(z, p) == 0, polrootspadic('x^2 - ap*'x + p, p, K))[1], c = vector(4), L = log(1 + p + O(p^K)), Rg, pred, t0 = getabstime());
    for(b = 1, p^3 - 1, if(b % p == 0, next);
      my(y = log(b + O(p^K)) / L, w = al^(-3) * S(b/p^3) - al^(-4) * S(b/p^2));
      for(j = 0, 3, c[j+1] += binomial(y, j) * w));
    Rg = ellpadicregulator(E, p, K, cv[3]) / L^3; pred = (1 - 1/al)^2 * Rg * tam / tors^2;
    my(cc = vector(4, j, modp2(c[j], p)), pp = modp2(pred, p)); ok = ok && cc[4] == pp && cc[1..3] == [0,0,0];
    print("  p = ", p, " (a_p = ", ap, "):  c_0..c_3 mod p^2 = ", cc, "   (1-1/alpha)^2 R_gamma Tam/tors^2 = ", pp, "   v(R) = ", valuation(Rg, p),
          if(cc[4] == pp, "   MATCH", "   differ"), "   ", (getabstime()-t0)\1000, " s"));
  print("  normalization confirmed (c_3 == BSD product and c_0..c_2 = 0 at all three p): ", ok));}
quit;
