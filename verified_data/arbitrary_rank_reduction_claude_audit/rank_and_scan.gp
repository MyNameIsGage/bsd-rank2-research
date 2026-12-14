\\ (a) 2-descent rank bounds; (b) v_p(R_gamma) for good ordinary p < 500 on 234446a1 (P = Cremona basis).
\\ Question: are the only positive valuations at 7 and 157 (Codex regulator.csv claim)?
E = ellinit([1,-1,0,-79,289]); P = [[6,-1],[4,3],[5,-2],[8,7]];
print("ellrank: ", ellrank(E)[1..2]);
{
  my(hits = List(), cnt = 0);
  forprime(p = 3, 500,
    if(234446 % p == 0, next);
    my(ap = ellap(E, p));
    if(ap % p == 0, next);                       \\ supersingular
    cnt++;
    my(v = valuation(ellpadicregulator(E, p, 4, P) / log(1 + p + O(p^4))^4, p));
    if(v > 0, listput(hits, [p, v])));
  print("good ordinary primes < 500 (excluding 2): ", cnt, "   positive v(R_gamma): ", Vec(hits));
}
quit
