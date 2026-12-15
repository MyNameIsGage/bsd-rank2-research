# Hypotheses for applying W. Zhang (2014) Thm 1.1/1.2 to E = 389a1 over K = Q(sqrt(-7)).
import cypari2
pari = cypari2.Pari(); pari.set_real_precision(40)
E = pari('ellinit([0,1,1,-2,0])')
print("389a1 conductor", pari.ellglobalred(E)[0], " ord_389(disc) =", pari.valuation(E[11], 389))
print("isogeny class of 389a1 (ellisomat):", pari.ellisomat(E)[1])
print("kronecker(-7,389) =", pari.kronecker(-7, 389), "(1 => 389 split in Q(sqrt(-7)), Heegner hypothesis with N^- = 1)")
Et = pari.ellinit(pari.elltwist(E, -7))
print("twist by -7: conductor", pari.ellglobalred(Et)[0], " analytic rank, leading value:", pari.ellanalyticrank(Et))
print("389a1 analytic rank:", pari.ellanalyticrank(E))
