\\ RC-1: numerical verification of the general-Weierstrass Cartier/sigma formulas
\\ for the fast regulator census (generalizing Section 6 of paper/sha389_p16231.tex).
\\
\\ Formulas under test (q >= 5 good ordinary, minimal model [a1,a2,a3,a4,a6]):
\\   f(x) = x^3 + (b2/4)x^2 + (b4/2)x + b6/4,  j = (q-1)/2,
\\   A = [x^(q-1)] f^j,  B = [x^(q-2)] f^j,   a_q == A,   e == b2 + 12 B/A   (mod q)
\\   sigma(t)/t = 1 + (a1/2) t + (8(a1^2+a2)+e)/24 t^2
\\                  + ((a1^3+2a1a2+2a3)/4 + a1 e/16) t^3 + O(t^4),   t = -x/y (ORIGINAL y)
\\   H_U = 2/(n^2 L) log_q(d_U / sigma(t_U)),  L = log_q(1+q),  nU = (A_U/d_U^2, B_U/d_U^3)
\\   R_gamma = H_P H_Q - (H_{P+Q} - H_P - H_Q)^2/4      (== ellpadicregulator/L^2)
\\
\\ Usage: gp -q verify_general.gp > verify_general.log
default(parisize, "1G");
default(parisizemax, "4G");

{CURVES = [["389a1", [0,1,1,-2,0],      [[0,0],[1,0]]],
          ["433a1", [1,0,0,0,1],       [[0,1],[-1,1]]],
          ["446d1", [1,-1,0,-4,4],     [[2,0],[1,0]]],
          ["563a1", [1,1,1,-15,16],    [[2,-2],[4,4]]],
          ["571b1", [0,1,1,-4,2],      [[1,0],[0,1]]],
          ["643a1", [1,0,0,-4,3],      [[1,0],[2,1]]]];}

QE = 5000;   \\ Cartier e-test bound
QH = 700;    \\ truncated-sigma regulator test bound (non-anomalous)
QA = 20000;  \\ anomalous-prime listing bound
QAH = 3000;  \\ anomalous regulator test bound

cartier(E, q) = {
  my(x = 'x, f, F, j = (q-1)/2);
  f = Mod(1,q)*(x^3 + E.b2/4*x^2 + E.b4/2*x + E.b6/4);
  F = f^j;
  [lift(polcoef(F, q-1)), lift(polcoef(F, q-2))];
}
e_cartier(E, q) = my(AB = cartier(E,q)); lift(Mod(E.b2,q) + 12*Mod(AB[2],q)/AB[1]);

\\ sigma(t)/t, general formula through t^3
{sig_gen(E, t, e) = my(a1=E.a1, a2=E.a2, a3=E.a3);
  1 + a1/2*t + (8*(a1^2+a2)+e)/24*t^2 + ((a1^3+2*a1*a2+2*a3)/4 + a1*e/16)*t^3;}
\\ negative control N1: 389a1 formula transplanted verbatim, (8+e)/24 t^2 with e = b2+12B/A
sig_naive(E, t, e) = 1 + (8+e)/24*t^2;
\\ negative control N2: general formula but linear a1 t/2 term dropped
sig_nolin(E, t, e) = sig_gen(E, t, e) - E.a1/2*t;

\\ log(d/sigma(t)) for nU with a given sigma(t)/t; mode 1 = t=-x/y, mode 2 = t'=-x/Y (completed square)
\\ The exact point nU (millions of digits at q ~ 3000) is computed once per (curve, U, n, q, K)
\\ and only its q-adic data are kept: [log_q(d/t), t, log_q(d/t'), t'] to precision q^K.
PTCACHE = Map();
ptdata(E, q, U, n, K) = {
  my(key = [E[1..5], U, n, q, K], r, V, d, t, t2, tp, tp2);
  if(mapisdefined(PTCACHE, key, &r), return(r));
  V = ellmul(E, U, n);
  if(V == [0], error("nU = O"));
  d = sqrtint(denominator(V[1]));
  t = -V[1]/V[2]; t2 = -V[1]/(V[2] + (E.a1*V[1] + E.a3)/2);
  tp = t + O(q^K); tp2 = t2 + O(q^K);
  r = [log(d/t + O(q^K)), tp, log(d/t2 + O(q^K)), tp2];
  mapput(PTCACHE, key, r);
  r;
}
logds(E, q, U, n, e, K, sg, mode) = {
  my(D = ptdata(E, q, U, n, K));
  \\ "+ O(q^K)" keeps the argument q-adic when a truncated series collapses to an exact integer
  if(mode == 1, D[1] - log(sg(E, D[2], e) + O(q^K)), D[3] - log(sg(E, D[4], e) + O(q^K)));
}
sig_completed(E, t, e) = 1 + (2*E.b2 + e)/24*t^2;   \\ even expansion in t' = -x/Y
\\ negative control N3: general formula with the cubic term dropped
sig_nocubic(E, t, e) = 1 + E.a1/2*t + (8*(E.a1^2+E.a2)+e)/24*t^2;
\\ reference: full Mazur-Tate sigma series from the ODE, c = s2 = (b2-e)/12, divided by t
{sigser(E, e, Nser) = my(t='t, z=ellformallog(E,Nser,t), om=deriv(z,t), x=ellformalpoint(E,Nser,t)[1], g, G1, G2);
  g = x - 1/z^2 + (E.b2-e)/12; G1 = intformal(g*om,t); G2 = intformal(G1*om,t); truncate(z*exp(-G2))/t;}
SGCACHE = Map();
sig_full(E, t, e) = {
  my(key = [E[1..5], Str(e)], S);
  if(!mapisdefined(SGCACHE, key, &S), S = sigser(E, e, 16); mapput(SGCACHE, key, S));
  subst(S, 't, t);
}

regH(E, q, P, Q, n, e, K, sg, mode) = {
  my(L = log(1+q+O(q^K)), S = elladd(E,P,Q), hP, hQ, hS);
  hP = 2*logds(E,q,P,n,e,K,sg,mode)/(n^2*L);
  hQ = 2*logds(E,q,Q,n,e,K,sg,mode)/(n^2*L);
  hS = 2*logds(E,q,S,n,e,K,sg,mode)/(n^2*L);
  hP*hQ - (hS-hP-hQ)^2/4;
}

\\ does U reduce to a singular point of the minimal model mod l?
singred(E, U, l) = {
  my(x = U[1], y = U[2]);
  if(valuation(denominator(x), l) > 0, return(0));
  (Mod(2*y + E.a1*x + E.a3, l) == 0) && (Mod(3*x^2 + 2*E.a2*x + E.a4 - E.a1*y, l) == 0);
}

{
print("RC-1 verify_general.gp  ", version());
summary = List();
foreach(CURVES, C,
  my(name = C[1], E = ellinit(C[2]), P = C[3][1], Q = C[3][2], G, N, bad, tor, rk, sat, okE=0, totE=0, badA=0,
     okH=0, totH=0, n1=0, n2=0, n3=0, okC=0, anom = List(), tq5, compflag = 0);
  G = ellglobalred(E); N = G[1]; bad = G[4][,1]~;
  my(cexp = lcm(vector(#G[5], k, G[5][k][4])));   \\ lcm of Tamagawa numbers: kills the component group
  tor = elltors(E)[1];
  print("\n=== ", name, "  a = ", C[2], "  N = ", N, " = ", factor(N), "  b2 = ", E.b2, "  disc = ", factor(E.disc));
  print("  on curve: ", [ellisoncurve(E,P), ellisoncurve(E,Q)], "   torsion order: ", tor, "   Tamagawa product: ", G[3]);
  for(k = 1, #G[5], my(ld = G[5][k]); print("  l = ", G[4][k,1], ": Kodaira ", ld[2], ", c_l = ", ld[4],
      ", singular reduction of (P,Q,P+Q): ", [singred(E,P,G[4][k,1]), singred(E,Q,G[4][k,1]), singred(E,elladd(E,P,Q),G[4][k,1])]);
      if(ld[4] > 1, compflag = 1));
  \\ saturation: index of <P,Q> in E(Q)/tors via ellsaturation at all primes < 200
  sat = ellsaturation(E, [P,Q], 200);
  print("  saturation (primes < 200): real-height regulator ratio = ",
        matdet(ellheightmatrix(E,[P,Q]))/matdet(ellheightmatrix(E,sat)));
  tq5 = ellap(E,5);
  print("  a_5 = ", tq5, (if(tq5 == -4, "   ** q=5 with m = 10 = 2q (q | m, not anomalous) **", "")));
  \\ ---- Test A: Cartier e versus PARI ellpadics2 ----
  forprime(q = 5, QE, if(N % q == 0, next); my(ap = ellap(E,q), AB, eC, eP);
    if(ap % q == 0, next);           \\ supersingular
    AB = cartier(E,q); totE++;
    if(Mod(AB[1] - ap, q) != 0, badA++);
    eC = e_cartier(E,q); eP = E.b2 - 12*ellpadics2(E,q,1);
    if(Mod(eC,q) == Mod(truncate(eP + O(q)), q), okE++));
  print("  Test A  (a_q == A and e == b2+12B/A vs b2-12*ellpadics2): ", okE, "/", totE, " e-matches; a_q != A at ", badA, " primes; q in [5,", QE, "]");
  \\ ---- Test B: truncated-sigma regulator vs ellpadicregulator, non-anomalous ----
  my(n4 = 0, n4tot = 0);
  forprime(q = 5, QH, if(N % q == 0, next); my(ap = ellap(E,q), m, n, e, RP, R, R1, R2, R3, R4, L, K = 7, v);
    if(ap % q == 0, next);
    m = q + 1 - ap; if(m % q == 0, next);
    n = lcm(m, cexp);
    e = e_cartier(E,q);
    L = log(1+q+O(q^K));
    RP = ellpadicregulator(E, q, K, [P,Q])/L^2;
    R  = regH(E,q,P,Q,n,e,K,sig_gen,1);
    R1 = regH(E,q,P,Q,n,e,K,sig_naive,1);
    R2 = regH(E,q,P,Q,n,e,K,sig_nolin,1);
    R3 = regH(E,q,P,Q,n,e,K,sig_completed,2);
    if(n != m, n4tot++; R4 = regH(E,q,P,Q,m,e,K,sig_gen,1); if(valuation(R4 - RP, q) < 2, n4++));
    totH++;
    v = valuation(RP, q);
    if(valuation(R - RP, q) >= 2, okH++, print("    MISMATCH q=", q, " v(RP)=", v, " v(R-RP)=", valuation(R-RP,q)));
    if(valuation(R1 - RP, q) < 2, n1++);
    if(valuation(R2 - RP, q) < 2, n2++);
    if(valuation(R3 - RP, q) >= 2, okC++);
    if(v != 0, print("    note: v_q(R_gamma) = ", v, " at q = ", q)));
  print("  Test B  (general sigma, Cartier e, n = lcm(m,c)) R_gamma == PARI mod q^2: ", okH, "/", totH, "  (good ordinary non-anomalous q in [5,", QH, "])");
  print("          completed-square parameter t'=-x/Y with 1+(2b2+e)t'^2/24: ", okC, "/", totH, " agree");
  print("          N1 (389a1 formula (8+e)/24 transplanted): ", n1, "/", totH, " FAIL mod q^2");
  print("          N2 (general formula without a1 t/2):      ", n2, "/", totH, " FAIL mod q^2");
  print("          N4 (n = m, no component-group correction; only primes with lcm(m,c) != m): ", n4, "/", n4tot, " FAIL mod q^2   [c-multiplier = ", cexp, "]");
  \\ ---- Anomalous primes ----
  forprime(q = 5, QA, if(N % q == 0, next); my(ap = ellap(E,q)); if(ap % q != 0 && (q + 1 - ap) % q == 0, listput(anom, [q, ap])));
  print("  anomalous / q|m primes q < ", QA, ": ", Vec(anom));
  foreach(anom, qa, my(q = qa[1], m = q + 1 - qa[2], n, K = 9, L, RP, eP, eC, vR, Rex, Rfull, Rt, Rnc, vals = List(), R0, R1);
    if(q > QAH, next);
    n = lcm(m, cexp);
    L = log(1+q+O(q^K));
    RP = ellpadicregulator(E, q, K, [P,Q])/L^2;
    vR = valuation(RP, q);
    eP = E.b2 - 12*ellpadics2(E,q,K);
    Rfull = regH(E,q,P,Q,n,eP,K,sig_full,1);          \\ full sigma, exact unit-root e
    Rex = regH(E,q,P,Q,n,eP,K,sig_gen,1);             \\ truncated at t^3, exact e
    eC = e_cartier(E,q);
    Rt  = regH(E,q,P,Q,n,eC,K,sig_gen,1);             \\ truncated at t^3, Cartier e (2nd digit 0)
    Rnc = regH(E,q,P,Q,n,eC,K,sig_nocubic,1);         \\ N3: cubic term dropped
    for(dg = 0, min(q-1, 30), listput(vals, valuation(regH(E,q,P,Q,n,eC + dg*q,K,sig_gen,1) - Rt, q)));
    print("    q=", q, " a_q=", qa[2], " m=", m, " n=", n, ": v(R_gamma)=", vR,
          " | full-sigma v(R-PARI)=", valuation(Rfull-RP,q),
          " | t^3-truncated, exact e: leading digit ", if(valuation(Rex-RP,q) > vR, "OK", "WRONG"),
          " | t^3-truncated, Cartier e: ", if(valuation(Rt-RP,q) > vR, "OK", "WRONG"),
          " | min v(R(2nd digit d)-R(0)), d<=30: ", vecmin(Vec(vals)[2..#vals]),
          " | N3 no-cubic: ", if(valuation(Rnc-RP,q) > vR, "OK", "WRONG")));
  listput(summary, [name, okE, totE, okH, totH, n1, n2, #anom]);
);
print("\nSUMMARY [curve, eOK, eTot, regOK, regTot, N1fail, N2fail, #anomalous<", QA, "]:");
foreach(summary, s, print("  ", s));
}
quit;
