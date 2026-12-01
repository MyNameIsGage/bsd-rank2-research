/* Direction 2 (modular symbols): congruence primes of f_E against EVERY Hecke-irreducible piece of the
   new cuspidal sign(+1) modular-symbol space at level N (rational AND non-rational newforms).
   For each piece H != E: g_H = gcd_p charpoly(T_p|H)(a_p(E)) over the first 8 good primes p.
   q | g_H is a necessary condition for f_E == g mod (prime above q). Output also dim H. */
default(parisize,10^9); default(parisizemax,4*10^9);
cong(a)={my(E=ellinit(a),N=ellglobalred(E)[1],M=msinit(N,2,1),S=mssplit(M,msnew(M)),pr=List(),out=List(),
   isE, g, cp, ape);
  forprime(p=2,200, if(N%p, listput(pr,p)); if(#pr>=8,break));
  for(i=1,#S, my(H=S[i],d=matsize(if(type(H)=="t_VEC",H[1],H))[2]);
     g=0; isE=(d==1);
     for(j=1,#pr, my(p=pr[j]); ape=ellap(E,p); cp=charpoly(mshecke(M,p,H)); if(d==1 && polcoef(cp,0)!=-ape, isE=0); g=gcd(g,subst(cp,x,ape)));
     if(!isE, listput(out,[d,g])));
  [N,Vec(out)]};
