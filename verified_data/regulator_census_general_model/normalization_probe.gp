\\ RC-1 normalization probe: full ODE sigma series vs PARI ellpadicregulator; expect R/RP = 1/4 exactly.
default(parisize,"400M");
sigser(E,c,N) = my(t='t, z=ellformallog(E,N,t), om=deriv(z,t), x=ellformalpoint(E,N,t)[1], g, G1, G2); g = x - 1/z^2 + c; G1=intformal(g*om,t); G2=intformal(G1*om,t); z*exp(-G2);
myhfull(E,q,U,n,S,K) = my(V=ellmul(E,U,n), d=sqrtint(denominator(V[1])), t=-V[1]/V[2], tp=t+O(q^K)); log(d/subst(truncate(S),'t,tp))/n^2;
{
foreach([[[0,1,1,-2,0],[0,0],[1,0],7],[[0,1,1,-2,0],[0,0],[1,0],13],[[1,0,0,0,1],[0,1],[-1,1],7],[[1,0,0,0,1],[0,1],[-1,1],11],[[1,-1,0,-4,4],[2,0],[1,0],5],[[1,-1,0,-4,4],[2,0],[1,0],7]], C,
 E=ellinit(C[1]); P=C[2];Q=C[3]; q=C[4]; K=10;
 m=q+1-ellap(E,q); s2=ellpadics2(E,q,K); S=sigser(E,s2,14);
 hP=myhfull(E,q,P,m,S,K); hQ=myhfull(E,q,Q,m,S,K); hS=myhfull(E,q,elladd(E,P,Q),m,S,K);
 R=hP*hQ-(hS-hP-hQ)^2/4; RP=ellpadicregulator(E,q,K,[P,Q]);
 L=log(1+q+O(q^K));
 print(C[1]," q=",q," ap=",ellap(E,q)," m=",m," R/RP=",R/RP, "   v(R/RP - 1/4) = ", valuation(R/RP-1/4,q), "  (precision of R/RP: O(q^", padicprec(R/RP,q), "))");
)}
