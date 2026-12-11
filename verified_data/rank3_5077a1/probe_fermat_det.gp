\\ RC-3 exploration probe (< 90 s).
\\ Hypothesis: for ordinary q with q not | m, R_gamma == det[ <.,.>_F ] mod q, where the E_2-free "Fermat-quotient" heights are
\\   H_F(U) = log_q(A_{nU}) / (n^2 L),  x(nU) = A/d^2   (RC-2 Remark: H(W) == log_q(A_W)/L mod q on E_1 cap E^0;
\\   RC-2 lemma with eps = 0: R mod q does not depend on E_2).  So exceptional primes (v_R >= 1) are zeros of an E_2-free determinant.
\\ Test: compare with the census (census.csv) at every ordinary non-anomalous kernel prime q <= QP.
default(parisize,"1G"); default(parisizemax,"4G");
read("kernel.gp");
E = ellinit(KCUR); QP = 5000;
{fdet(q) = my(m = q+1-ellap(E,q), n = m, L = log(1+q+O(q^4)), H = vector(6), G = matrix(3,3));
  for(i = 1, 6, my(Wi = psi_init(E, PTS[i]), V, A); if(Wi[2] % q == 0, return(0));
    V = eds(Wi, n, q^4); A = lift(PTS[i][1]*V[2]^2 - V[1]*V[3]); H[i] = log(A + O(q^4))/(n^2*L));
  G[1,1] = H[1]; G[2,2] = H[2]; G[3,3] = H[3]; G[1,2] = G[2,1] = (H[4]-H[1]-H[2])/2;
  G[2,3] = G[3,2] = (H[5]-H[2]-H[3])/2; G[1,3] = G[3,1] = (H[1]+H[3]-H[6])/2; matdet(G);}
\\ census rows: q -> [v_R, digit]
CS = Map(); {my(lines = readstr("census.csv")); for(k = 2, #lines, my(f = strsplit(lines[k], ","));
  if(f[4] == "ordinary" && f[7] == "kernel", mapput(CS, eval(f[1]), [eval(f[5]), eval(f[6])])));}
agree = 0; tot = 0; zeros = List();
{forprime(q = 7, QP, if(!mapisdefined(CS, q), next); my(c = mapget(CS, q), Rf = fdet(q)); if(Rf == 0, next); tot++;
  my(vf = valuation(Rf, q), ok = if(c[1] >= 1, vf >= 1, vf == 0 && lift(Rf + O(q)) == c[2]));
  agree += ok; if(vf >= 1, listput(zeros, [q, vf, c[1]])); if(!ok, print("disagree q=", q, " census ", c, " fermat v=", vf)));}
print("Fermat-quotient det vs census, R mod q, ordinary q <= ", QP, ": ", agree, "/", tot, " agree");
print("zeros of the Fermat determinant mod q [q, v(det_F), v_R census]: ", Vec(zeros));
\\ and at q = 661: rank of the 3x3 pairing mod q (census shows v_R = 1)
q = 661; m = q+1-ellap(E,q); G = kreg(E, q, cartier_e(E,q)[1], 7)[2];
{print("q=661: v(G_ij) = ", matrix(3,3,i,j,valuation(G[i,j],q)), "   rank of G mod q = ", matrank(matrix(3,3,i,j,Mod(lift(G[i,j]+O(q)),q))),
      "   kernel mod q = ", matker(matrix(3,3,i,j,Mod(lift(G[i,j]+O(q)),q)))~);}
quit;
