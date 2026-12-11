/* SS-8 probe (<= 90 s). Question: for the 18 rank-two optimal curves of conductor <= 1000,      */
/* (a) is c_E = 1 by Antigravity's cuspidal-homology pairing, deg_alg = |<x+,x->| / covol, equal */
/*     to ellmoddegree(E) = deg/c_E^2, and independently by ellweilcurve Smith invariants [1,1]? */
/* (b) which curves have p | Tam or c_inf = 1 at a supersingular prime 5 <= p < 1000?            */
/* Falsifier: any ratio deg_alg/ellmoddegree != 1, or Smith invariants != [1,1] for the curve.   */
if (default(parisizemax) < 2000000000, default(parisizemax, 2000000000));
read("curves18.gp");
{
if (type(LOGF) == "t_POL", LOGF = "probe18.log"); if (type(I0) == "t_POL", I0 = 1); if (type(I1) == "t_POL", I1 = #CURVES);
t0 = getwalltime();
for (i = I0, min(I1, #CURVES),
  [lab, N, a] = CURVES[i];
  E = ellinit(a);
  gr = ellglobalred(E);
  if (gr[1] != N, error("conductor mismatch ", lab));
  minimal = (ellminimalmodel(E)[1..5] == E[1..5]);
  Tam = gr[3]; cinf = if (E.disc > 0, 2, 1); tors = elltors(E)[1];
  rk = ellrank(E)[1..2]; w = ellrootno(E);
  iso = ellisomat(E)[1]; niso = #iso;
  /* (a) Antigravity's pairing */
  [M0, xpm] = msfromell(E, 0); xp = xpm[1]; xm = xpm[2];
  ip = mspetersson(M0, xp, xm); md = ellmoddegree(E);
  Lc = mslattice(M0, mscuspidal(M0));
  Pm = mspetersson(M0, Mat([xp, xm]), Lc); dP = denominator(Pm);
  ed = select(x -> x != 0, matsnf(dP * Pm));
  covol = vecprod(ed) / dP^2; degalg = abs(ip) / covol;
  /* independent: ellweilcurve Smith invariants of E's lattice in the modular lattice */
  W = ellweilcurve(E); sm = "?";
  for (k = 1, #W[1], if (W[1][k].j == E.j, sm = W[2][k]));
  /* (b) supersingular primes 5 <= p < 1000 */
  ss = select(p -> ellap(E, p) == 0, primes([5, 999]));
  bad = select(p -> Tam % p == 0, ss);
  s = Str(lab, " N=", N, " min=", minimal, " rk=", rk, " w=", w, " tors=", tors, " niso=", niso,
        " Tam=", Tam, " cinf=", cinf,
        " | md=", md, " ip=", ip, " covol=", covol, " deg_alg=", degalg, " cE^2=", degalg/md,
        " smith=", sm,
        " | ss=", ss, " p|Tam=", bad); print(s); write(LOGF, s));
write(LOGF, Str("wall_ms=", getwalltime() - t0));
}
quit
