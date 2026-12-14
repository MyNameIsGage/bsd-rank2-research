\\ Probe C (hypothesis, falsifiable): on curves NOT drawn from Cremona order (small-coefficient
\\ minimal models, ranks 1-3 proven by ellrank), with p in {5,7,11,13}, p | m, p !| Tam, iota = 1:
\\   (i)  v(kappa) >= 1  <=>  v(R) >= -1 or E(Q_p)[p] != 0;
\\   (ii) for m = 10: min(2, v(kappa)) = min(2, v(R)+2 + v(c6) - 1), and split <=> 25 | c6.
\\ Time budget ~80 s.
read("audit.gp");
{
  my(t0 = getabstime(), n = 0, f1 = 0, f2 = 0, f3 = 0, byrank = [0,0,0], seenN = Map(), m10 = 0);
  setrand(20261214);
  while(getabstime() - t0 < 80000,
    my(ai = [random(2), random(3)-1, random(2), random(61)-30, random(121)-60], E, N);
    E = ellinit(ai); if(E == [] || E.disc != ellminimalmodel(E).disc, next);
    N = ellglobalred(E)[1]; if(N > 10^6 || mapisdefined(seenN, N), next);
    foreach([5,7,11,13], p,
      if(N % p == 0, next);
      my(m = p + 1 - ellap(E, p)); if(m % p, next);
      if(ellglobalred(E)[3] % p == 0, next);
      my(rk = iferr(ellrank(E), e, [0,1]));
      if(rk[1] != rk[2] || rk[1] == 0 || rk[1] > 3, next);
      my(o = iferr(audit(Str("N",N,"_",ai), ai, p), e, 0));
      if(type(o) != "t_VEC", next);   \\ iota = 0 or error
      mapput(seenN, N, 1);
      n++; byrank[o[5]]++;
      my(vR = o[7], vK = o[8], vc6 = o[9], sp = o[10]);
      if((vK >= 1) != (vR >= -1 || sp), f1++; print("CRITERION FAIL ", o));
      if(m == 10, m10++;
        my(vc = if(type(vc6) == "t_STR", 99, vc6));
        if(min(2, vK) != min(2, vR + 2 + vc - 1), f2++; print("ORDER10 FAIL ", o));
        if(sp != (vc >= 2), f3++; print("SPLIT FAIL ", o)))));
  print("Probe C: pairs ", n, " by rank ", byrank, "; m=10 pairs ", m10, "; criterion fails ", f1, "; order-10 fails ", f2, "; split<=>25|c6 fails ", f3);
}
