\\ Rank-3 census, step 1: curve and basis for 5077a1.
default(parisize,"1G"); default(parisizemax,"4G");
E = ellinit([0,0,1,-7,6]); G = ellglobalred(E);
B = [[-2,3],[-1,3],[0,2]];
print("model a-invariants = ", E[1..5], "   b2,b4,b6,b8 = ", [E.b2,E.b4,E.b6,E.b8]);
print("minimal: ", ellminimalmodel(E)[1..5] == E[1..5], "   conductor = ", G[1], "  isprime = ", isprime(G[1]));
print("discriminant = ", E.disc, " = ", factor(E.disc), "   j = ", E.j);
print("Tamagawa: ", G[3], "  local data at 5077: ", elllocalred(E,5077));
print("torsion = ", elltors(E));
print("c_inf (real components) = ", if(E.disc > 0, 2, 1));
print("points on curve: ", vector(3,i,ellisoncurve(E,B[i])));
print("analytic rank: ", ellanalyticrank(E)[1], "   L'''(E,1) = ", ellanalyticrank(E)[2]);
H = ellheightmatrix(E,B); print("real regulator (PARI normalization) = ", matdet(H));
S = ellsaturation(E, B, 1000); print("saturation at all primes < 1000: index = ", matdet(ellheightmatrix(E,B))/matdet(ellheightmatrix(E,S)));
\\ integrality of the polarization points
{for(i=1,3, for(j=i+1,3, my(s = elladd(E,B[i],B[j]), d = ellsub(E,B[i],B[j]));
  print("P", i, "+P", j, " = ", s, "   P", i, "-P", j, " = ", d)));}
print("psi_2 = 2y+1 at generators: ", vector(3,i,2*B[i][2]+1));
\\ timing of PARI routines at large q
{foreach([1009, 10007, 49999, 99991], q, if(!isprime(q), q = nextprime(q));
  my(t0 = getabstime(), s2 = ellpadics2(E,q,2), t1 = getabstime(), R = ellpadicregulator(E,q,3,B), t2 = getabstime());
  print("q=", q, "  a_q=", ellap(E,q), "  ellpadics2(.,2): ", t1-t0, " ms   ellpadicregulator(.,3): ", t2-t1, " ms   v(R/log^3)=", valuation(R,q) - 0));}
quit;
