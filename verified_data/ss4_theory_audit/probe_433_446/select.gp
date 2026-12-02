/* Provenance and prime selection for probe.gp.
   Models: 433a1 = [1,0,0,0,1] as in verified_data/claude_experimental_angles/bench.gp;
           446d1 = [1,-1,0,-4,4] as in verified_data/sw_exclusions/evaluator/446d1_7.json (a_7 = -4) and
           synthesis/sw_exclusions_closed.md (a_3001 = 38). Elldata is not installed, so labels are not checked by PARI.
   Selection: the first two primes p >= 5 with a_p = 0 and p not dividing N. */
{foreach([["389a1",[0,1,1,-2,0]],["433a1",[1,0,0,0,1]],["446d1",[1,-1,0,-4,4]]], C,
  my(E = ellinit(C[2]), gr = ellglobalred(E), S = select(p -> ellap(E,p) == 0 && gr[1] % p, primes([5,3000])));
  print(C[1], " N=", gr[1], " analytic_rank=", ellanalyticrank(E)[1], " w=", ellrootno(E), " Tam=", gr[3],
        " tors=", elltors(E)[1], " disc_sign=", sign(E.disc), " isogeny_class_size=", #ellisomat(E)[1],
        " first_two_ss_p>=5=", S[1..2]));
E = ellinit([1,-1,0,-4,4]); print("446d1 provenance: a_7=", ellap(E,7), " (receipt -4)  a_3001=", ellap(E,3001), " (table 38)");
}
quit
