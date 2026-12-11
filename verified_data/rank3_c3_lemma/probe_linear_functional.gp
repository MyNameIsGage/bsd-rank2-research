\\ RC-4 exploration probe (< 90 s per prime).
\\ Observation: the linear-term total of the depth-2 lemma for c_3 is 0 mod p^2 at p = 7, 11 (audit_c3.log).
\\ Define Lambda(g) = sum_{b mod p^2, p not | b, 1 <= b < p^2} p alpha^-3/(2b) g(l(b)) S_b  (mod p^2), so the lemma for weight F gives
\\   c_F == Riemann_2(F) + Lambda(F'),  Riemann_2(F) = sum_b F(l(b)) mu(b + p^2 Z_p).
\\ Hypothesis H: Lambda(F_j') == 0 mod p^2 for j < ... ?  Measure Lambda on 1, y, y^2 and on F_j' (j = 1..4) for 5077a1 (rank 3) and 389a1 (rank 2).
default(parisizemax, 4000000000);
{run(cv, plist) = my(E = ellinit(cv), M, phi); [M, phi] = msfromell(E, 1);
  foreach(plist, p, my(K = 8, ap = ellap(E, p), al = select(z -> valuation(z, p) == 0, polrootspadic('x^2 - ap*'x + p, p, K))[1],
      sv = (x) -> mseval(M, phi, [oo, x]), Lm = vector(4), dF = [y -> 1, y -> y - 1/2, y -> (3*y^2 - 6*y + 2)/6, y -> (4*y^3 - 18*y^2 + 22*y - 6)/24], LF = vector(4));
    for(b = 1, p^2 - 1, if(b % p == 0, next);
      my(y = log(b + O(p^K)) / log(1 + p + O(p^K)), Sb = sum(t = 0, p - 1, t * sv((b + p^2*t) / p^3)), w = p * al^(-3) / (2*b) * Sb);
      for(k = 1, 3, Lm[k] += w * y^(k-1)); for(j = 1, 4, LF[j] += w * dF[j](y)));
    my(r = (z) -> lift(Mod(truncate(z + O(p^2)), p^2)));
    print(cv, " p=", p, ":  Lambda(1), Lambda(y), Lambda(y^2) mod p^2 = ", vector(3, k, r(Lm[k])), "    Lambda(F_j') j=1..4 = ", vector(4, j, r(LF[j]))));}
run([0,0,1,-7,6], [7, 11, 13]);
run([0,1,1,-2,0], [7, 11, 13]);
quit;
