\\ RC-5 extension: independent PARI cross-check of every exceptional hit (v_R >= 1) from census_ext.gp (hits_ext.gp), plus the
\\ Prop 2.1 / Lemma 2.2 data and the predicted c_3 mod q^2 under #Sha[q] = 1 (SW Thm 6.1 leading term; c_3 normalized by Omega_E).
default(parisize, "2G"); default(parisizemax, "6G");
read("kernel_gen.gp"); read("hits_ext.gp");
{BASES = Map(); mapput(BASES, "16811a1", [[0,0,1,-1,6],     [[0,2],[1,2],[-2,0]]]);
                mapput(BASES, "18097b1", [[1,1,1,-10,6],    [[2,-1],[0,2],[3,-6]]]);
                mapput(BASES, "18562c1", [[1,0,1,-20,30],   [[3,-1],[2,-2],[-1,7]]]);
                mapput(BASES, "18745a1", [[0,1,1,-146,636], [[9,-12],[7,2],[58/9,44/27]]]);}
{foreach(HITS, h, if(h[6] < 1, next);
  my(lab = h[1], q = h[2], cb = mapget(BASES, lab), K0 = kinit(cb[1], cb[2]), E = K0[1], K = 8, L = log(1+q+O(q^K)),
     RP, es, ec, rk, ap = ellap(E, q), al, eps, gr = ellglobalred(E), tam, tors = elltors(E)[1], pred, lp = [], N = gr[1], ok, t0 = getabstime());
  print("=== ", lab, "  q = ", q, "  a_q = ", ap, "  m = ", q + 1 - ap, "  class ", h[5], "  (census: v_R = ", h[6], ", digit ", h[7], ", ", h[8], ")");
  RP = ellpadicregulator(E, q, K, cb[2]) / L^3;
  es = E.b2 - 12*ellpadics2(E, q, K); ec = cartier_e(E, q)[1];
  rk = kreg(K0, q, ec, 7);
  print("  PARI: v(R_gamma) = ", valuation(RP, q), "   R_gamma mod q^3 = ", lift(Mod(truncate(RP/q^valuation(RP,q)) , q^(3-valuation(RP,q)))), " * q^", valuation(RP,q),
        "   (digits: ", lift(Mod(truncate(RP/q),q)), " q + ", lift(Mod(truncate((RP - q*lift(Mod(truncate(RP/q),q)))/q^2), q)), " q^2)");
  print("  Cartier e == b2 - 12 ellpadics2 (mod q): ", Mod(ec,q) == Mod(lift(es + O(q)), q),
        "   kernel vs PARI: v(diff) = ", if(rk == 0, "n/a", valuation(rk[2] - RP, q)), " (need >= 2)");
  \\ Lemma 2.2
  my(mult = [], lpr = 0);
  for(i = 1, #gr[4][,1], my(l = gr[4][i,1], lr = elllocalred(E, l)); if(lr[2] >= 5 && valuation(E.disc, l) % q != 0, mult = concat(mult, [[l, lr[2]-4, valuation(E.disc,l)]])));
  forprime(l = 2, 500, if(N % l == 0 || l == q, next); my(a = ellap(E, l), d = Mod(a^2 - 4*l, q)); if(d != 0 && !issquare(d), lpr = [l, a, a^2 - 4*l]; break));
  print("  Lemma 2.2: multiplicative l with q not | ord_l(Delta): ", mult, " [l, I_n, ord]   good l' with a^2-4l' nonzero nonsquare mod q: ", lpr,
        "   => surjective: ", #mult > 0 && lpr != 0, "   isogeny class size ", #ellisomat(E)[1]);
  \\ Euler factor, prediction
  al = select(z -> valuation(z, q) == 0, polrootspadic('x^2 - ap*'x + q, q, K))[1];
  eps = (1 - 1/al)^2; tam = gr[3];
  pred = eps * RP * tam / tors^2;
  print("  alpha mod q^2 = ", lift(Mod(truncate(al), q^2)), "   (1-1/alpha)^2 mod q^2 = ", lift(Mod(truncate(eps), q^2)), " (v = ", valuation(eps, q), ")",
        "   Tam = ", tam, "   tors = ", tors);
  print("  predicted c_3 (if #Sha[q] = 1) = (1-1/alpha)^2 R_gamma Tam / tors^2 == ", lift(Mod(truncate(pred), q^2)), " = ", lift(Mod(truncate(pred/q), q)), " * q  (mod q^2)",
        "   Prop 2.1: v(#Sha[q^oo]) <= v(c_3) - ", valuation(eps,q) + valuation(RP,q) + valuation(tam,q) - 2*valuation(tors,q));
  print("  SW Thm 1.1 range (N <= 30000, q < 1000): ", N <= 30000 && q < 1000, "   ", (getabstime()-t0)\1000, " s"));}
\\ engine normalization data per hit curve: modular-symbol integrality, Manin constant
{my(done = List()); foreach(HITS, h, if(h[6] < 1 || setsearch(Set(done), h[1]), next); listput(done, h[1]);
  my(E = ellinit(mapget(BASES, h[1])[1]), M, phi, v); [M, phi] = msfromell(E, 1); v = mseval(M, phi);
  print(h[1], ": plus symbol on ", #v, " generators integral: ", denominator(v) == 1, ", content ", content(v), ";  Manin constant (ellweilcurve): ", ellweilcurve(E)[2]))}
quit;
