/* SS-8 probe, light pass for the six composite conductors where mslattice(mscuspidal) overflows  */
/* or exceeds 90 s: c_E via ellweilcurve Smith invariants only (method B), plus md, |<x+,x->|,   */
/* Tam, c_inf and supersingular primes 5 <= p < 1000. Method A (covol) is NOT run here.          */
if (type(LOGF) == "t_POL", LOGF = "probe18_lite.log");
read("curves18.gp");
{
t0 = getwalltime();
for (i = I0, I1,
  [lab, N, a] = CURVES[i];
  E = ellinit(a); gr = ellglobalred(E);
  if (gr[1] != N, error("conductor mismatch ", lab));
  minimal = (ellminimalmodel(E)[1..5] == E[1..5]);
  Tam = gr[3]; cinf = if (E.disc > 0, 2, 1); tors = elltors(E)[1];
  rk = ellrank(E)[1..2]; w = ellrootno(E); niso = #ellisomat(E)[1];
  [M0, xpm] = msfromell(E, 0); ip = mspetersson(M0, xpm[1], xpm[2]); md = ellmoddegree(E);
  W = ellweilcurve(E); sm = "?";
  for (k = 1, #W[1], if (W[1][k].j == E.j, sm = W[2][k]));
  ss = select(p -> ellap(E, p) == 0, primes([5, 999]));
  bad = select(p -> Tam % p == 0, ss);
  s = Str(lab, " N=", N, " min=", minimal, " rk=", rk, " w=", w, " tors=", tors, " niso=", niso,
        " Tam=", Tam, " cinf=", cinf, " | md=", md, " ip=", ip, " covol=NOT_RUN",
        " (2/cinf)*|ip|=", 2*abs(ip)/cinf, " smith=", sm, " | ss=", ss, " p|Tam=", bad);
  print(s); write(LOGF, s));
write(LOGF, Str("wall_ms=", getwalltime() - t0));
}
quit
