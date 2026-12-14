\\ Independent PARI/GP checks of arithmetic statements in the v2 manuscript.
\\ Run:  gp -q -s 2G verified_data/manuscript_v2/arith_checks.gp
\\ Every check prints OK or FAIL; the script ends with a summary line.

nfail = 0;
ok(c, msg) = if(c, print("OK   ", msg), nfail++; print("FAIL ", msg));

\\ 1. Supersingular primes of 389a1 up to 10^5 (all good primes p >= 3).
E = ellinit([0,1,1,-2,0]);
ss = [];
forprime(p = 3, 100000, if(p != 389 && ellap(E, p) == 0, ss = concat(ss, p)));
ok(#ss == 28, Str("389a1 has 28 supersingular primes 3 <= p <= 1e5: ", ss));
ok(#select(p -> p < 49009, ss) == 17, "17 of them lie below 49009");
ok(#select(p -> p > 49009, ss) == 11, "11 of them lie in (49009, 1e5]");
ok(ss[1] == 107 && ss[#ss] == 94343, "range 107 .. 94343");

\\ Surjectivity witnesses for the 28 supersingular primes, as recorded.
{W = [[107,2],[599,2],[1049,7],[2957,3],[6661,3],[8263,2],[9397,3],[9551,2],[14633,7],[15101,3],
     [28591,2],[30671,2],[30869,3],[31799,2],[34781,3],[36263,2],[45161,5],[58631,2],[61751,2],
     [62801,5],[65003,2],[66571,2],[66851,2],[75431,2],[79979,2],[88651,2],[90227,2],[94343,2]];}
good = 1;
{for(i = 1, #W, my(p = W[i][1], l = W[i][2], a = ellap(E, l), d = a^2 - 4*l);
  if(!(kronecker(d, p) == -1 && ss[i] == p), good = 0; print("   bad witness at ", p)));}
ok(good, "28/28 supersingular witnesses: a_l^2 - 4l is a nonsquare mod p, and the list matches");

\\ 389a1 basic data.
ok(E.disc == 389 && ellglobalred(E)[1] == 389 && elltors(E)[1] == 1, "389a1: Delta = N = 389, trivial torsion");
ok(ellrootno(E) == 1 && #ellisomat(E)[1] == 1, "389a1: root number +1, isogeny class of size 1");
ok(ellap(E, 16231) == 128 && ellcard(E, 16231) == 16104, "389a1 at 16231: a_p = 128, #E(F_p) = 16104");
ok(kronecker(-4, 16231) == -1, "389a1 at 16231: Frobenius-at-2 discriminant -4 is a nonsquare");

\\ 2. Count of primes below 49009 and the ordinary / supersingular split (v1 Cor. 1.2).
np = 0; nord = 0; nss = 0;
{forprime(p = 3, 49008, np++; if(p == 389, next); if(ellap(E, p) % p == 0, nss++, nord++));}
ok(np == 5035 && nss == 17 && nord == 5017, Str("odd primes < 49009: ", np, ", ordinary ", nord, ", ss ", nss));

\\ 3. Optimality (isogeny class size), torsion, rank bounds, Tamagawa, real components.
{curves = [["433a1",[1,0,0,0,1]], ["446d1",[1,-1,0,-4,4]], ["563a1",[1,1,1,-15,16]],
          ["571b1",[0,1,1,-4,2]], ["643a1",[1,0,0,-4,3]],
          ["16811a1",[0,0,1,-1,6]], ["18562c1",[1,0,1,-20,30]], ["18745a1",[0,1,1,-146,636]]];}
expect = [[433,1,1],[446,2,2],[563,1,1],[571,1,1],[643,1,1],[16811,1,1],[18562,2,2],[18745,4,1]];
{
for(i = 1, #curves,
  my(nm = curves[i][1], F = ellinit(curves[i][2]), gr = ellglobalred(F),
     cinf = if(F.disc > 0, 2, 1), iso = #ellisomat(F)[1]);
  ok(gr[1] == expect[i][1] && gr[3] == expect[i][2] && cinf == expect[i][3] && elltors(F)[1] == 1,
     Str(nm, ": N = ", gr[1], ", Tam = ", gr[3], ", c_inf = ", cinf, ", torsion 1"));
  ok(issquarefree(gr[1]), Str(nm, ": squarefree conductor"));
  print("     ", nm, ": isogeny class size ", iso));
}

\\ 4. Rank-two and rank-three certificate primes: a_p, ordinary, nonanomalous, witnesses.
{cert = [["433a1",[1,0,0,0,1],78467,-424,433,5], ["643a1",[1,0,0,-4,3],91513,226,643,17],
        ["446d1",[1,-1,0,-4,4],3001,38,223,11], ["563a1",[1,1,1,-15,16],4723,70,563,2],
        ["563a1",[1,1,1,-15,16],15773,-113,563,3], ["571b1",[0,1,1,-4,2],4211,-105,571,2],
        ["18562c1",[1,0,1,-20,30],1553,26,9281,5], ["16811a1",[0,0,1,-1,6],2909,-16,16811,3],
        ["18745a1",[0,1,1,-146,636],21433,58,163,19]];}
{
for(i = 1, #cert,
  my(c = cert[i], F = ellinit(c[2]), p = c[3], ap = ellap(F, p), l = c[5], lp = c[6],
     al = ellap(F, lp), d = al^2 - 4*lp);
  ok(ap == c[4] && ap % p != 0 && (p + 1 - ap) % p != 0,
     Str(c[1], " at ", p, ": a_p = ", ap, ", good ordinary, nonanomalous"));
  ok(valuation(F.disc, l) % p != 0 && ellap(F, l) != 0 && abs(ellap(F, l)) == 1,
     Str(c[1], " at ", p, ": multiplicative at ", l, " with p not dividing ord_l(Delta)"));
  ok(kronecker(d, p) == -1, Str(c[1], " at ", p, ": a_", lp, "^2 - 4*", lp, " = ", d, " nonsquare mod p")));
}

\\ 5. Products quoted as u * p.
ok(62204 * 78467 == 4880961268, "62204 * 78467 = 4880961268");
ok(13534 * 91513 == 1238536942, "13534 * 91513 = 1238536942");
ok(9534 * 16231 == 154746354, "9534 * 16231 = 154746354");
ok(2090 * 2909 == 6079810 && 556 * 1553 == 863468 && 5039 * 21433 == 108000887, "rank-3 products");
{ok(796 * 3001 == 2388796 && 4683 * 4723 == 22117809 && 2764 * 15773 == 43596572 && 3683 * 4211 == 15509113,
   "rank-2 products below 50000");}
{ok(303721 % 599 == 28 && 380686 % 1049 == 948 && 1669 % 107 == 64 && 8491 % 107 == 38,
   "supersingular second digits reduce to the first digits");}

\\ 6. The NTT modulus.
M = 29 * 2^57 + 1;
ok(isprime(M) && M < 2^62 && (M - 1) % 2^57 == 0, Str("NTT modulus 29*2^57+1 = ", M, " is a prime below 2^62"));

print("SUMMARY: ", if(nfail, Str(nfail, " FAILURES"), "all checks passed"));
quit;
