/* PARI/GP script:
   1. Confirm the complete set of odd supersingular primes of 389a1 in [3, 49009).
   2. Compute R_gamma = ellpadicregulator(E, p, 4, [[0,0],[1,0]]) / log(1 + p + O(p^5))^2
      for all 17 supersingular primes.
   3. Output exact residues -R_{gamma,omega} mod p and (2*R_{gamma,omega} + R_{gamma,phi(omega)}) mod p
      together with p-adic valuations for independent BSD cross-check.
*/
{
E = ellinit([0, 1, 1, -2, 0]);
P = [0, 0];
Q = [1, 0];

/* 1. Completeness census in [3, 49009) */
ss = List();
total_odd = 0;
forprime(p = 3, 49008,
  total_odd++;
  if(p != 389,
    ap = ellap(E, p);
    if(ap % p == 0,
      listput(ss, [p, ap]);
    );
  );
);
print("CENSUS_ODD_PRIMES=", total_odd);
print("CENSUS_SS_COUNT=", #ss);
print("CENSUS_SS_LIST=", [x[1] | x <- Vec(ss)]);
print("CENSUS_ALL_AP_ZERO=", vecsum([x[2] != 0 | x <- Vec(ss)]) == 0);

/* 2. Regulator computation for all 17 primes */
print("PRIME,V_W,V_PHIW,NEG_RW_MOD_P,TWO_RW_PLUS_RPHIW_MOD_P,ELAPSED_MS");
for(i = 1, #ss,
  p = ss[i][1];
  t0 = getwalltime();
  lg = log(1 + p + O(p^5));
  R = ellpadicregulator(E, p, 4, [P, Q]);
  Rg = R / lg^2;
  Rw = Rg[1];
  Rpw = Rg[2];
  vw = valuation(Rw, p);
  vpw = valuation(Rpw, p);
  neg_rw = lift(Mod(-truncate(Rw), p));
  comb = lift(Mod(2*truncate(Rw) + truncate(Rpw), p));
  dt = getwalltime() - t0;
  printf("%d,%d,%d,%d,%d,%d\n", p, vw, vpw, neg_rw, comb, dt);
);
quit;
}
