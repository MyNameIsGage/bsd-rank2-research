PL=[107,599,1049,2957,6661,8263,9397,9551,14633,15101,28591,30671,30869,31799,34781,36263,45161];
/* Consistency probe (not a proof): predict c2^+ and c2^- mod p from PARI's p-adic
   heights, assuming the supersingular p-adic BSD formula with #Sha = 1, in the exact
   form validated at p = 107 (../signed_c2_p107/padic_bsd_107.gp):
     (1-F/p)^-2 * U * tors^2/(Tam*2!) = 2*Reg_p   (connected period; factor 2 = full/connected),
     U = 2*log(1+p)^2 * (c2^+/p, -c2^-/p),  F = [0,-p;1,a_p].
   Solving: U = 4*(1-F/p)^2*Reg_p*Tam/tors^2, c2^+ = p*U[1]/(2h^2), c2^- = -p*U[2]/(2h^2).
   Input: PL (vector of primes). Output one line per prime. */
default(parisizemax, 4000000000);
E = ellinit([0,1,1,-2,0]);
tam = ellglobalred(E)[3]; tors = elltors(E)[1];
{
for (i = 1, #PL,
  my(p = PL[i], w = getwalltime(), R, F, U, h, cp, cm);
  if (ellap(E,p) != 0, error("not supersingular"));
  R = ellpadicregulator(E, p, 8, [[0,0],[1,0]]);
  F = [0,-p;1,ellap(E,p)];
  U = 4*(matid(2) - F/p)^2 * R~ * tam / tors^2;
  h = log(1 + p + O(p^10));
  cp = p*U[1]/(2*h^2); cm = -p*U[2]/(2*h^2);
  print("p=", p, " pred_c2plus_conn=", lift(Mod(truncate(cp), p)), " v(cp)=", valuation(cp,p),
        " pred_c2minus_conn=", lift(Mod(truncate(cm), p)), " v(cm)=", valuation(cm,p),
        " tam=", tam, " tors=", tors, " wall_ms=", getwalltime()-w));
}
quit
