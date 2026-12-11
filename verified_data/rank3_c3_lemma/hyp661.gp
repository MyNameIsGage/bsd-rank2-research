\\ RC-4: hypotheses of Proposition 2.1 (paper prop:bound) for (5077a1, p = 661), and the predicted residue of c_3 mod p^2.
default(parisize, "1G");
E = ellinit([0,0,1,-7,6]); p = 661; B = [[-2,3],[-1,3],[0,2]]; K = 10;
ap = ellap(E, p);
{print("p = ", p, "  a_p = ", ap, "  #E(F_p) = ", p + 1 - ap, "  good: ", E.disc % p != 0, "  ordinary: ", ap % p != 0,
   "  anomalous: ", (p + 1 - ap) % p == 0);}
\\ Lemma 2.2 (lem:image): multiplicative prime l with p not | ord_l(Delta), and a good l' with a_l'^2 - 4 l' a nonzero nonsquare mod p
print("l = 5077: reduction type (elllocalred) = ", elllocalred(E, 5077)[1..2], " (exponent 1 = multiplicative),  ord_5077(Delta) = ", valuation(E.disc, 5077));
{my(cnt = 0); forprime(l = 2, 200, if(l == p || E.disc % l == 0, next); my(a = ellap(E, l), d = Mod(a^2 - 4*l, p));
  if(d != 0 && !issquare(d), print("l' = ", l, ": a_l' = ", a, ", a^2 - 4l' = ", a^2 - 4*l, " is a nonzero nonsquare mod ", p); cnt++; if(cnt == 3, break)));}
print("isogenies (ellisomat): ", ellisomat(E)[2], "   (degree matrix of the isogeny class: no 661-isogeny)");
\\ unit root, Euler factor, regulator
al = select(z -> valuation(z, p) == 0, polrootspadic('x^2 - ap*'x + p, p, K))[1];
eul = (1 - 1/al)^2;
L = log(1 + p + O(p^K)); Rg = ellpadicregulator(E, p, K, B) / L^3;
print("alpha mod p^2 = ", lift(Mod(truncate(al), p^2)), "   (1 - 1/alpha)^2 mod p^2 = ", lift(Mod(truncate(eul), p^2)), "   v = ", valuation(eul, p));
{print("R_gamma = ", Rg + O(p^3), "   v_p(R_gamma) = ", valuation(Rg, p), "   R_gamma mod p^3 = ", lift(Mod(truncate(Rg), p^3)),
      " = ", lift(Mod(truncate(Rg/p), p)), " p + ", lift(Mod(truncate((Rg - p*lift(Mod(truncate(Rg/p),p)))/p^2), p)), " p^2");}
pred = eul * Rg;   \\ times #Sha * prod c_l / tors^2 = 1 under #Sha[p] = 1 (c_5077 = 1, torsion trivial)
{print("predicted c_3 (if #Sha[661] = 1) = (1-1/alpha)^2 R_gamma == ", lift(Mod(truncate(pred), p^2)), " = ", lift(Mod(truncate(pred/p), p)), " p  (mod p^2)");}
{print("Sha bound (prop:bound, r = 3): v(#Sha[p^oo]) <= v(c_3) - v((1-1/alpha)^2) - v(R_gamma) - v(Tam) + 2 v(tors) = v(c_3) - ", valuation(eul,p) + valuation(Rg,p));}
\\ analytic Sha (real BSD), for context: L'''(E,1)/3! = Omega_E * Reg * #Sha * Tam / tors^2  (PARI ellheight is the BSD normalization in 2.19)
{my(Lr = ellanalyticrank(E), Om = E.omega[1] * 2, Reg = matdet(ellheightmatrix(E, B)), sha = Lr[2] / 6 / (Om * Reg));
  print("analytic rank ", Lr[1], ";  #Sha_an = L'''(1)/3! / (Omega_E * Reg) = ", sha);}
quit;
