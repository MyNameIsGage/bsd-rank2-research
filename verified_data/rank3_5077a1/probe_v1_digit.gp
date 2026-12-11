\\ RC-3 probe (< 90 s). Hypothesis: at an exceptional prime (v_q(R_gamma) = 1) the unit digit (R_gamma/q mod q) is -1, as at 5077a1/661.
\\ Test on RC-1's two v = 1 hits (433a1/13, 446d1/7) and 5077a1/661, via PARI ellpadicregulator (R_gamma = reg / L^r).
default(parisize,"1G");
{foreach([["433a1",[1,0,0,0,1],[[0,1],[-1,1]],13],["446d1",[1,-1,0,-4,4],[[2,0],[1,0]],7],["5077a1",[0,0,1,-7,6],[[-2,3],[-1,3],[0,2]],661]], C,
  my(E = ellinit(C[2]), q = C[4], K = 8, L = log(1+q+O(q^K)), R = ellpadicregulator(E,q,K,C[3])/L^#C[3]);
  print(C[1], " q=", q, ": v(R_gamma) = ", valuation(R,q), "   R_gamma/q mod q = ", lift(R/q + O(q)), "   (== -1 mod q: ", lift(R/q+O(q)) == q-1, ")"));}
quit;
