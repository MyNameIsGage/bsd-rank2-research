\\ RC-2 probe (< 90 s). Hypothesis: the scalar b in Lemma (3) is 0 (Lambda == 0 mod q) iff E(Q_q)[q] != 0.
\\ Test 1 (all q): lift a point R of order q in E(F_q) to Rt in E(Z_q); E(Q_q)[q] != 0 iff q*Rt lies in E_2, i.e. v(t(q*Rt)) >= 2.
\\ Test 2 (q = 5, 17 only): count Z_q-roots of the q-division polynomial that give Q_q-points.
default(parisize,"1G"); default(parisizemax,"4G");
K = 10;
{splitv(E, q) = my(Eq = ellinit(E, q), m = ellcard(Eq), R, x0, y0, D, Rt, S);
  until(R != [0], R = ellmul(Eq, random(Eq), m / q));
  x0 = lift(R[1]) + O(q^K); D = (E.a1*x0 + E.a3)^2 + 4*(x0^3 + E.a2*x0^2 + E.a4*x0 + E.a6);
  y0 = (-(E.a1*x0 + E.a3) + sqrt(D)) / 2;
  if(valuation(y0 - lift(R[2]), q) < 1, y0 = (-(E.a1*x0 + E.a3) - sqrt(D)) / 2);
  S = ellmul(E, [x0, y0], q); valuation(-S[1]/S[2], q);}
{divroots(E, q) = my(r = polrootspadic(elldivpol(E, q), q, K), c = 0);
  for(i = 1, #r, my(x0 = r[i], D = (E.a1*x0 + E.a3)^2 + 4*(x0^3 + E.a2*x0^2 + E.a4*x0 + E.a6)); if(D == 0 || issquare(D), c++)); c;}
{foreach([["389a1",[0,1,1,-2,0],[859]],["433a1",[1,0,0,0,1],[5,541]],["446d1",[1,-1,0,-4,4],[5,17]],["563a1",[1,1,1,-15,16],[5,71,223]],
          ["571b1",[0,1,1,-4,2],[1993]],["643a1",[1,0,0,-4,3],[971]],["5077a1",[0,0,1,-7,6],[5,887]]], C,
  my(E = ellinit(C[2])); foreach(C[3], q, my(v = splitv(E, q));
    print(C[1], " q=", q, ": v(t(q*lift)) = ", v, "  => E(Q_q)[q] ", if(v >= 2, "!= 0 (split)", "= 0 (non-split)"),
      if(q <= 17, Str("   | psi_q roots giving Q_q-points: ", divroots(E, q)), ""))));}
quit;
