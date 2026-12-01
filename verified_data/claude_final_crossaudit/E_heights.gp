/* Claude audit E: 1050c1, 1058c1 and 2834d1 checks for the Cassels-Tate / height-normalization note.
   Own code. ellpadicL(E,p,n,0,r) is read as the r-th T-coefficient; both coefficient and r!-derivative readings are printed. */
default(parisizemax,8*10^9); default(parisize,10^9);
lg6=log(6+O(5^12));
A=ellinit([1,1,0,5250,112500]); gA=ellglobalred(A);
print("1050c1: N=",gA[1]," rank ",ellanalyticrank(A)[1]," Tam ",gA[3]," tors ",elltors(A)[1]," L(1)/Omega_full ",lfun(A,1)/(ellbsd(A)*elltors(A)[1]^2/gA[3]));
E=ellinit([1,0,1,0,2]); g=ellglobalred(E); P=[-1,1]; Q=[0,1];
print("1058c1: N=",g[1]," onP ",ellisoncurve(E,P)," onQ ",ellisoncurve(E,Q)," rank ",ellrank(E)[1..2]," Tam ",g[3]," tors ",elltors(E)[1]," Tam/T^2 mod 5 = ",Mod(g[3],5)/elltors(E)[1]^2);
print("  regulator of <P,Q> = ",matdet(ellheightmatrix(E,[P,Q]))," (Cremona allbsd 1058c1: 0.206240920804398; equal => P,Q is a Z-basis mod torsion)");
hp(X)=ellpadicregulator(E,5,12,[X]);   /* cyclotomic height pairing <X,X>, PARI normalization */
hPQ=(hp(elladd(E,P,Q))-hp(P)-hp(Q))/2;
G=[hp(P),hPQ;hPQ,hp(Q)]/lg6;
print("  Gram/log_5(6) mod 125: ",apply(x->lift(Mod(x,5^3)),G),"   /2: ",apply(x->lift(Mod(x/2,5^3)),G),"   (Codex G=(68,12;12,26), G/2=(34,6;6,13))");
print("  det check: det(G) vs ellpadicregulator([P,Q])/log^2 : ",lift(Mod(matdet(G),5^3))," ",lift(Mod(ellpadicregulator(E,5,12,[P,Q])/lg6^2,5^3)));
B=[1,1;0,1]; Gpq=B~*G*B; print("  basis (P,P+Q): 6*Gram mod 125: ",apply(x->lift(Mod(6*x,5^3)),Gpq),"  3*Gram: ",apply(x->lift(Mod(3*x,5^3)),Gpq),"   (published (33,105;105,83))");
Rg=ellpadicregulator(E,5,12,[P,Q])/lg6^2; a5=ellap(E,5); al=Mod(a5,5); eps=(1-1/al)^2;
print("  a_5=",a5," eps=(1-1/alpha)^2 mod 5 = ",eps,"   R_gamma (ellpadicregulator/log5(6)^2) mod 5 = ",Mod(Rg,5));
c2=ellpadicL(E,5,8,0,2)/(2*lg6^2); print("  c2 = ellpadicL(r=2)/(2! log5(6)^2) = ",c2," mod 5: ",Mod(c2,5),"   predicted c2 = eps*R_gamma*Tam/T^2 = ",eps*Mod(Rg,5)*2);
/* localization rows and Tate weights at 131,151 */
dl(Eb,T,Y)={for(k=0,4, if(ellmul(Eb,T,k)==Y, return(k))); error("not cyclic")};
firstgen(Eb,b,N)={for(x=0,b-1, my(pts=vecsort(apply(t->lift(t),ellordinate(Eb,x)))); for(k=1,#pts, my(Pt=[Mod(x,b),Mod(pts[k],b)]); if(ellmul(Eb,Pt,N/5)!=[0],return(Pt)))); error("none")};
{ my(Ul=[],bw=[]); foreach([131,151],l, my(Eb=ellinit(E,l),N=ellcard(E,l),Hh,T,row,tp,zg,w,gpr=znprimroot(l));
   Hh=firstgen(Eb,l,N); T=ellmul(Eb,Hh,N/5);
   row=vector(2,i, dl(Eb,T,ellmul(Eb,[Mod([P,Q][i][1],l),Mod([P,Q][i][2],l)],N/5)));
   tp=elltatepairing(Eb,T,Hh,5)^((l-1)/5); zg=gpr^((l-1)/5); w=znlog(tp,zg);
   print("  l=",l," #E=",N," 5-part cyclic:",#ellgroup(Eb)==1||ellgroup(Eb)[2]%5!=0," row=",row," weight b=",w%5);
   Ul=concat(Ul,[row]); bw=concat(bw,[w]));
   my(U=Mod(matrix(2,2,i,j,Ul[i][j]),5)); print("  D_I = det(U)^2 * b1*b2 mod 5 = ",matdet(U)^2*bw[1]*bw[2]); }
/* 2834d1 vertical residues */
F=ellinit([1,-1,1,-8109,-279017]); c0=ellpadicL(F,5,6); a5F=ellap(F,5); epsF=(1-1/Mod(a5F,5))^2;
print("2834d1: a_5=",a5F," eps=",epsF," c0=",c0," v5(c0)=",valuation(c0,5)," c0/25 mod 5 = ",Mod(c0/25,5),"  (Codex 4)");
c2F=ellpadicL(F,5,8,0,2)/(2*lg6^2); print("  c2 = ",c2F," mod5 ",Mod(c2F,5),"  (Codex c_{r+2}=4)");
