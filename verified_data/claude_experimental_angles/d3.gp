/* Direction 3: p-adic formal-group / regulator invariants vs Sha[p].
   PREREGISTERED NULL (written before running): v_p(Reg_p) and the formal-group depth of E(Q) are functions of
   E(Q) -> E(Q_p) only; Sha classes are locally trivial, so their distributions should NOT differ between
   Sha[p]!=0 and Sha[p]=0.  POSITIVE CONTROL: v_p(Lstar_p over Reg_p) from ellpadicbsd should jump with v_p(#Sha).
   Only good ordinary p (p !| N, a_p != 0 mod p). */
default(parisize,10^9); default(parisizemax,4*10^9);
depth(E,P,p)={my(m=ellcard(E,p),Q=ellmul(E,P,m)); if(Q==[0],return(1000)); valuation(-Q[1]/Q[2],p)};
d3(a,p,n,withbsd)={my(E=ellminimalmodel(ellinit(a)),N=ellglobalred(E)[1],g,R,dep,B,vs=-99,shap=-1);
  if(N%p==0 || ellap(E,p)%p==0, return("skip"));
  g=ellrank(E); if(g[1]<1, return("norank"));
  g=ellsaturation(E,g[4],100);
  R=ellpadicregulator(E,p,n,g);
  dep=vector(#g,i,depth(E,g[i],p));
  if(withbsd, B=ellpadicbsd(E,p,n); if(B[1]==#g, shap=B[2]/R; vs=valuation(shap,p)));
  [N,#g,ellap(E,p),valuation(R,p),dep,vecmin(dep),vs,if(shap==-1,-1,lift(shap+O(p^3)))]};
