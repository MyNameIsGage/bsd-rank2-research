\\ Rank-3 census, step 4: independent PARI cross-check of every exceptional hit (v_R >= 1) and every anomalous prime.
\\ Input: hits_list.gp (HITS = [[q, v_R, digit, 0 (unused), class], ...], written by make_hits.py from census.csv).
\\ Anomalous primes also get the RC-2 split flag: E(Q_q)[q] != 0 iff v(t(q*lift)) >= 2 for a Z_q-lift of a point of order q.
\\ For each q: R_PARI = ellpadicregulator(E,q,K,B)/log_q(1+q)^3 and e* = b2 - 12*ellpadics2(E,q,K);
\\ checks: Cartier e == e* mod q;  v_q(R_PARI) == v_R;  kernel and PARI agree mod q^2 (ordinary) or mod Z_q (anomalous).
default(parisize, "2G"); default(parisizemax, "6G");
read("kernel.gp"); read("hits_list.gp");
E = ellinit(KCUR); B = [[-2,3],[-1,3],[0,2]];
{splitv(E, q) = my(Eq = ellinit(E, q), m = ellcard(Eq), R, x0, y0, D, S, K = 8);
  until(R != [0], R = ellmul(Eq, random(Eq), m / q));
  x0 = lift(R[1]) + O(q^K); D = (E.a1*x0 + E.a3)^2 + 4*(x0^3 + E.a2*x0^2 + E.a4*x0 + E.a6);
  y0 = (-(E.a1*x0 + E.a3) + sqrt(D)) / 2; if(valuation(y0 - lift(R[2]), q) < 1, y0 = (-(E.a1*x0 + E.a3) - sqrt(D)) / 2);
  S = ellmul(E, [x0, y0], q); valuation(-S[1]/S[2], q);}
print("q | class | v_R kernel | v_R PARI | Cartier e == e* mod q | v(R_ker - R_PARI) (need) | E(Q_q)[q] | secs");
okall = 1;
{foreach(HITS, h, my(q = h[1], cls = h[5], K = 6, t0 = getabstime(), L = log(1+q+O(q^K)), RP, es, ec, rk, need, ok, vd);
  RP = ellpadicregulator(E, q, K, B) / L^3;
  es = E.b2 - 12*ellpadics2(E, q, K);
  ec = cartier_e(E, q)[1];
  rk = kreg(E, q, ec, 7);
  need = if(cls == "anomalous", 0, 2);
  vd = if(rk == 0, "n/a (psi_2 == 0: PARI-only prime)", valuation(rk[1] - RP, q));
  ok = (valuation(RP, q) == h[2]) && (Mod(ec, q) == Mod(lift(es + O(q)), q)) && (rk == 0 || valuation(rk[1] - RP, q) >= need);
  okall = okall && ok;
  print(q, " | ", cls, " | ", h[2], " | ", valuation(RP, q), " | ", Mod(ec,q) == Mod(lift(es + O(q)),q), " | ", vd, " (>= ", need, ") | ",
        if(cls == "anomalous", if(splitv(E,q) >= 2, "!= 0 (split)", "= 0"), "-"), " | ", (getabstime()-t0)\1000, if(ok, "", "   <-- MISMATCH")));}
print("\nall hits confirmed by PARI: ", okall);
quit;
