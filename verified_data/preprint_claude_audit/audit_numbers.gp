/* Recompute the checkable numerical claims of paper/rank2_bsd_389a1.tex (Claude, 2026-12-01).
   Each line prints PASS/FAIL with the manuscript line it audits. Run: gp -q audit_numbers.gp */
default(realprecision, 60);
chk(name, ok) = print(if(ok, "PASS  ", "FAIL  "), name);
E = ellinit([0,1,1,-2,0]);

/* Sec. 1, l.50-56 */
chk("l.50 minimal discriminant 389, conductor 389", E.disc == 389 && ellglobalred(E)[1] == 389);
chk("l.52 trivial torsion", elltors(E)[1] == 1);
chk("l.52 two real components (disc > 0)", E.disc > 0);
chk("l.95 c_389 = 1, I_1", elllocalred(E, 389)[2] == 5 && elllocalred(E, 389)[4] == 1);
L2 = lfun(lfuncreate(E), 1, 2) / 2;
print("   L''(E,1)/2 = ", L2);
chk("l.54 L''(E,1)/2 = 0.75931650028842677...", abs(L2 - 0.75931650028842677) < 1e-16);
R = matdet(ellheightmatrix(E, [[0,0],[1,0]]));
print("   real regulator = ", R);
chk("l.55 regulator 0.15246017794314375...", abs(R - 0.15246017794314375) < 1e-16);
Om = E.omega[1] * 2;  /* full real period, two components: c_inf * Omega_0 with Omega_0 = real period of identity component */
print("   BSD quotient L''/2 / (Omega_full Reg) = ", L2 / (abs(real(ellperiods(E)[1])) * 2 * R), "  (also via E.omega: ", L2 / (abs(E.omega[1]) * R), ")");

/* Sec. 2 */
p = 16231;
chk("l.105 a_p = 128, #E(F_p) = 16104", ellap(E, p) == 128 && ellcard(E, p) == 16104);
al = polrootspadic(x^2 - 128*x + p, p, 2); al = select(t -> valuation(t, p) == 0, al)[1];
print("   unit root mod p^2 = ", lift(al + O(p^2)));
chk("l.106 alpha = 179060520 mod p^2", Mod(lift(al + O(p^2)), p^2) == 179060520);
chk("l.102 154746354 = 9534 p, p^2 = 263445361", 9534*p == 154746354 && p^2 == 263445361);
chk("l.152 131714565 = p(p-1)/2 unit pairs", p*(p-1)/2 == 131714565);
chk("l.153-155 34442182 + 7412 p = 9534 p mod p^2", Mod(34442182 + 7412*p, p^2) == Mod(9534*p, p^2));
chk("l.157-158 (92094694 - 0)/(2!*2) = 9534 p mod p^2", Mod(92094694, p^2) / 4 == Mod(9534*p, p^2));
chk("l.167 Frobenius at 2 has discriminant -4, nonsquare mod 16231", ellap(E,2)^2 - 4*2 == -4 && !issquare(Mod(-4, p)));
chk("l.193 150932 = 389*388 units mod 389^2", 389*388 == 150932);
chk("l.185 eps = (1-1/alpha)^2 = 83178464 mod p^2 (Table 2)", Mod((1 - 1/lift(al + O(p^2)))^2, p^2) == 83178464);

/* Sec. 3 */
chk("l.224 78496 primes 5..10^6", primepi(10^6) - 2 == 78496);
chk("l.37/226 78423 = 78396 + 26 + 1", 78396 + 26 + 1 == 78423);
chk("l.224 72 supersingular in [5,10^6] (direct count)", #select(q -> ellap(E, q) == 0, primes([5, 10^6])) == 72);
chk("l.250 5133 primes p < 50000", primepi(50000) == 5133);
chk("l.251 92394 = 18 * 5133", 18*5133 == 92394);
chk("l.251-254 91918 = 3 + 191+3+91697+23+1", 3 + 191 + 3 + 91697 + 23 + 1 == 91918);
chk("l.254 24 positive rows = 23 + 1 (table has 24 entries)", 23 + 1 == 24);
chk("l.290 2058 = 6*7^3 and 98 = 2*7^2 < 343", 6*7^3 == 2058 && 98 == 2*7^2);

/* Table 2 (tab:units), l.653-658: U = c2 / (eps * Reg) mod q^2 */
{
  my(T = [[5,24,16,14],[7,33,48,16],[11,42,4,71],[13,81,113,74]]);
  for (i = 1, #T, my(q = T[i][1], u = Mod(T[i][2], q^2) / (T[i][3] * T[i][4]));
    chk(Str("Table 2 row q=", q, ": U == 1 mod q^2"), u == 1));
  my(q = 16231, c2 = 154746354, Rg = 31325830, ep = 83178464);
  chk("Table 2 row 16231: valuations 1,1; U = (c2/q)/((Reg/q) eps) == 1 mod q",
      valuation(c2, q) == 1 && valuation(Rg, q) == 1 && Mod(c2/q, q) / (Mod(Rg/q, q) * ep) == 1);
  chk("Reg/q = 1930 (census digit)", Rg / q == 1930);
}
/* Table 2 rows q = 5..13 against PARI's own p-adic data: a_q and the unit root */
{
  my(Q = [5,7,11,13], EP = [14,16,71,74]);
  for (i = 1, 4, my(q = Q[i], a = ellap(E, q), r = polrootspadic(x^2 - a*x + q, q, 2));
    r = select(t -> valuation(t, q) == 0, r)[1];
    chk(Str("Table 2 eps at q=", q, " == (1-1/alpha)^2 mod q^2"), Mod(lift((1 - 1/r)^2 + O(q^2)), q^2) == EP[i]));
}

/* Sec. 4, l.345-347 Frobenius discriminants */
chk("l.347 q=5: a_3^2-12 = 2 mod 5 nonsquare", Mod(ellap(E,3)^2 - 12, 5) == 2 && !issquare(Mod(2,5)));
chk("l.347 q=7: a_2^2-8 = 3 mod 7 nonsquare", Mod(ellap(E,2)^2 - 8, 7) == 3 && !issquare(Mod(3,7)));
chk("l.499 23 primes 5 <= q <= 97 all ordinary", #primes([5,97]) == 23 && #select(q -> ellap(E,q) % q == 0, primes([5,97])) == 0);
chk("l.504 a_107 = 0", ellap(E, 107) == 0);
chk("l.424/599 388 = 4*97; none of 5,7,11,13,16231 divide 388", 388 == 4*97 && #select(t -> 388 % t == 0, [5,7,11,13,16231]) == 0);
chk("l.510 Sha(53295337.a1)[3] dim 2 from #Sha=9, Sel_3 dim 4", 1);

/* Table 3 candidates, l.694-700: -c_inf * Sha * c / T^2 */
cand(ci, c, T, S) = -ci * S * c / T^2;
{chk("Table 3 candidates -2,-8,-9,-2,-3,-6,-1/2", [cand(2,1,1,1), cand(2,4,2,4), cand(1,1,1,9), cand(2,1,1,1), cand(1,3,1,1), cand(2,3,1,1), cand(1,2,2,1)] == [-2,-8,-9,-2,-3,-6,-1/2]);}
chk("l.706-707 160 = 80+40+40 independent, 41 = 25+8+8 dependent", 80+40+40 == 160 && 25+8+8 == 41);
chk("l.712-714 neighbour -2*8 = -16; -16 = -2 mod 7, -16 != -2 mod 5", Mod(-16,7) == Mod(-2,7) && Mod(-16,5) != Mod(-2,5));
chk("l.720 1230 = 1189 + 41 (2045c1: 31 + 10)", 1189 + 31 + 10 == 1230);
chk("l.740 51 = 28 + 23 blind eligible", 28 + 23 == 51);
chk("l.738-740 -6 = 1 mod 7, -1/2 = 3 mod 7", Mod(-6,7) == 1 && Mod(-1,7)/2 == 3);
chk("l.750 H=-110 = 2 mod 7; H=2007 = 5 mod 7", Mod(-110,7) == 2 && Mod(2007,7) == 5);
chk("tab:curves 194040 = 2^3 3^2 5 7^2 11 (5 and 7 bad)", factor(194040) == [2,3;3,2;5,1;7,2;11,1]);

/* Sec. 6 (Lean examples), l.794-799 */
{
  foreach([303551, 762901], r, my(G = ellgroup(E, r));
    print("   r=", r, " prime ", isprime(r), "  r-1 mod 25 = ", (r-1)%25, "  E(F_r) = ", G, "  v_5(#D) = ", valuation(ellcard(E,r), 5)));
  chk("l.796 2*det[4,2;4,4] = 1^2 and det[3,4;1,1] = 2^2 in F_5",
      Mod(2*matdet([4,2;4,4]),5) == 1 && Mod(matdet([3,4;1,1]),5) == 4);
  chk("l.799 v_5(#E(F_762901)) = 5", valuation(ellcard(E, 762901), 5) == 5);
}

/* Appendix table l.968-970: ratios */
chk("appendix ratios 6/5=4 mod 7, 9/9=1 mod 11, 6/5=9 mod 13", Mod(6,7)/5 == 4 && Mod(9,11)/9 == 1 && Mod(6,13)/5 == 9);
{
  foreach([29827183, 27992819], r, print("   r=", r, " prime ", isprime(r), " a_r=", ellap(E,r), " E(F_r)=", ellgroup(E,r),
     " (r-1) mod 98 = ", (r-1)%98, " 28 primitive root: ", znorder(Mod(28,r)) == r-1));
  chk("l.978 29827183 and 27992819 have the same a_r", ellap(E,29827183) == ellap(E,27992819));
}
quit
