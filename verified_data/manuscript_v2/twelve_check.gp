\\ Recompute the columns of Table tab:twelve (v1 table, carried into v2) for 389a1.
\\ a_p, Euler factor (1-1/alpha)^2 mod p, R_gamma mod p (PARI ellpadicregulator,
\\ divided by log_p(1+p)^2), the BSD quotient c2/(eps R) mod p, and the nonsquare witness.
E = ellinit([0,1,1,-2,0]);
P = [[0,0],[1,0]];
T = [[48859,96,48157,17273,12115,2],[48869,-400,7270,17402,35300,3],[48871,203,2073,33029,19117,2],[48883,-178,8140,15261,47929,2],[48889,-237,11365,46193,17495,19],[48907,-226,9368,42779,26112,2],[48947,-135,38129,4303,34464,2],[48953,90,32182,9882,3887,7],[48973,119,11833,16561,11569,3],[48989,322,30518,15729,45839,3],[48991,-226,37080,16911,24250,2],[49003,-207,5142,35971,40858,2]];
{
  my(bad = 0, ps = []);
  forprime(q = 48859, 49003, if(q != 389, ps = concat(ps, q)));
  if(#ps != 12 || ps != vector(12, i, T[i][1]), bad++; print("FAIL prime list ", ps));
  for(i = 1, #T,
    my([p, a, c2, R, eps, l] = T[i], ap = ellap(E, p));
    if(ap != a, bad++; print("FAIL a_p ", p));
    my(al = polrootspadic(x^2 - ap*x + p, p, 4));
    al = if(valuation(al[1], p) == 0, al[1], al[2]);
    my(e = (1 - 1/al)^2);
    if(lift(Mod(truncate(e), p)) != eps, bad++; print("FAIL eps ", p, " ", lift(Mod(truncate(e),p))));
    my(Rg = ellpadicregulator(E, p, 3, P) / log(1 + p + O(p^4))^2);
    if(valuation(Rg, p) != 0 || lift(Mod(truncate(Rg), p)) != R, bad++; print("FAIL R ", p, " ", Rg));
    if(Mod(c2, p) != Mod(eps*R, p), bad++; print("FAIL quotient ", p));
    my(al2 = ellap(E, l));
    if(kronecker(al2^2 - 4*l, p) != -1, bad++; print("FAIL witness ", p));
    print(p, " ok"));
  print(if(bad, "SUMMARY: FAILURES ", "SUMMARY: all twelve rows check, failures = "), bad);
}
quit
