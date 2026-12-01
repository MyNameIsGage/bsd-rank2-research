/* Scripted checks of the arithmetic displayed in synthesis/uniformity_lemma_deepdive.md,
   plus an independent attempt at the five length-two Kurihara coefficients (Claude). */
default(parisizemax, 3*10^9);
chk(name, ok) = print(if(ok, "PASS  ", "FAIL  "), name);

q = 16231;
G0 = [4156, 4464; 4464, 15980]; v = [4023; 10598];
chk("det G0 == 0 mod 16231", Mod(matdet(G0), q) == 0);
sl = Mod(-1, q) / 12 * (v~ * matadjoint(G0) * v)[1, 1];
print("   slope -(1/12) v^T adj(G0) v mod q = ", lift(sl), "   (document: -1250 = ", lift(Mod(-1250, q)), ")");
chk("slope == -1250", sl == Mod(-1250, q));
chk("cancelling residue 13350/1250 == 11697", Mod(13350, q) / 1250 == Mod(11697, q));
chk("13350 - 1250*12085 == 1930", Mod(13350 - 1250 * 12085, q) == 1930);
chk("theta E2 = (12085^2 - 112)/12 == 9516", (Mod(12085, q)^2 - 112) / 12 == Mod(9516, q));
chk("9534 / (10820 * 1930) == 1 mod 16231", Mod(9534, q) / (10820 * 1930) == 1);
chk("R/q digits: 1930 + 3981*16231 == 64617541 (PARI ellpadicregulator, audit_census)", 1930 + 3981 * q == 64617541);
chk("c4(389a1) == 112", ellinit([0,1,1,-2,0]).c4 == 112);
chk("b2(389a1) == 4", ellinit([0,1,1,-2,0]).b2 == 4);

/* table totals */
elig = [35,25,20,25,8,3,2,5,4,1,2,2]; ind = [20,20,20,20,8,3,2,5,4,1,2,2];
chk("independent total == 107", vecsum(ind) == 107);
chk("eligible total == 132", vecsum(elig) == 132);
chk("dependent total == 25", vecsum(elig) - vecsum(ind) == 25);
chk("Bezout -175*838 + 121*1212 == 2", -175*838 + 121*1212 == 2);
chk("small lift ratio 2/3^2 == 3 == -2 mod 5", Mod(2, 5) / 9 == Mod(-2, 5));
chk("formal rows h1=4,h2=6,w=1 mod 7: defects 4+2, 6+2 cancel", Mod(4 + 2, 7) + Mod(6 + 2, 7) == 0 && Mod(4 + 2, 7) != 0);
chk("quartic 2 == -4^2*3 mod 5", Mod(2, 5) == -16 * 3);
print("   Kummer independence density |GL2(F7)|/7^4 = ", 2016/2401., "  dependent fraction ", 1 - 2016/2401.);
chk("Kurihara residues: -6,-2730,1668,37852,3256 mod 5,7,7,11,13 == 4,0,2,1,6", [Mod(-6,5), Mod(-2730,7), Mod(1668,7), Mod(37852,11), Mod(3256,13)] == [Mod(4,5), Mod(0,7), Mod(2,7), Mod(1,11), Mod(6,13)]);

/* Independent attempt at the mixed length-two coefficients.
   D = sum_{a in (Z/n)^x} L1(a) L2(a) M+(a/n), n = l1 l2, Li(a) = least nonnegative discrete log
   of a mod li to the least primitive root, M+ in identity-component units (PARI msfromell sign +1,
   units confirmed in the blind-test calibration). */
lpr(r) = { my(f = factor(r-1)[,1]); for(g = 2, r-1, my(ok = 1); for(i = 1, #f, if(Mod(g, r)^((r-1)/f[i]) == 1, ok = 0; break)); if(ok, return(g))); }
E = ellinit([0,1,1,-2,0]); M0 = msfromell(E, 1); M = M0[1]; xp = M0[2];
kur(l1, l2, qq) =
{
  my(n = l1 * l2, g1 = lpr(l1), g2 = lpr(l2), T1 = vector(l1 - 1), T2 = vector(l2 - 1), a, D = 0);
  a = 1; for(k = 0, l1 - 2, T1[a] = k; a = a * g1 % l1);
  a = 1; for(k = 0, l2 - 2, T2[a] = k; a = a * g2 % l2);
  for(b = 1, n - 1, if(b % l1 == 0 || b % l2 == 0, next);
    D += T1[b % l1] * T2[b % l2] * mseval(M, xp, [oo, b / n]));
  my(adm = [(l1 - 1) % qq, (ellap(E, l1) - l1 - 1) % qq, (l2 - 1) % qq, (ellap(E, l2) - l2 - 1) % qq]);
  print("   q=", qq, " (", l1, ",", l2, ")  E(F_l)[q] ranks: ", [#select(d -> d % qq == 0, ellgroup(E, l1)), #select(d -> d % qq == 0, ellgroup(E, l2))]);
  print("   q=", qq, " (", l1, ",", l2, ")  admissibility residues ", adm, "  D = ", D, "  D mod q = ", lift(Mod(numerator(D), qq) / denominator(D)));
  D;
}
{
  my(L = [[5,41,61,-6],[7,113,281,-2730],[7,113,673,1668],[11,397,991,37852],[13,131,911,3256]], D);
  for(i = 1, #L, D = kur(L[i][2], L[i][3], L[i][1]);
    print("      document integer ", L[i][4], "   ratio D/doc = ", if(L[i][4], D / L[i][4], "n/a")));
}


/* Advisor follow-ups (second pass) */
chk("(1 - 1/a_q)^2 == 10820 at q=16231, a_q=128", (1 - 1/Mod(128, 16231))^2 == Mod(10820, 16231));
chk("a_16231(389a1) == 128", ellap(E, 16231) == 128);
/* Kurihara integer lifts with logs reduced mod q into [0,q-1] */
kurq(l1, l2, qq) =
{
  my(n = l1 * l2, g1 = lpr(l1), g2 = lpr(l2), T1 = vector(l1 - 1), T2 = vector(l2 - 1), a, D = 0);
  a = 1; for(k = 0, l1 - 2, T1[a] = k % qq; a = a * g1 % l1);
  a = 1; for(k = 0, l2 - 2, T2[a] = k % qq; a = a * g2 % l2);
  for(b = 1, n - 1, if(b % l1 == 0 || b % l2 == 0, next);
    D += T1[b % l1] * T2[b % l2] * mseval(M, xp, [oo, b / n]));
  D;
}
{
  my(L = [[5,41,61,-6],[7,113,281,-2730],[7,113,673,1668],[11,397,991,37852],[13,131,911,3256]], D);
  for(i = 1, #L, D = kurq(L[i][2], L[i][3], L[i][1]);
    print("   logs mod q: q=", L[i][1], " (", L[i][2], ",", L[i][3], ")  D = ", D, "  document ", L[i][4], "  D/doc = ", D / L[i][4], "  D mod q = ", lift(Mod(numerator(D), L[i][1]) / denominator(D))));
}
quit;
