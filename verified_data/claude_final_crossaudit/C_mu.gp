/* Claude independent audit C: conductor-27 doubled real symbols m_j = 2 Re Lambda(4^j/27)/Omega of 53295337.a1,
   Lambda(r) = sum a_n e(nr)/n = -2 pi i int_r^{i oo} f, recovered WITHOUT modular symbols from twisted L-values:
     for even primitive chi mod 27:  sum_j conj(chi)(4^j) m_j = tau(conj chi) L(E,chi,1)/Omega       (Birch)
   and the 3 imprimitive Fourier components vanish when a_3 = 0 and L(E,1) = 0 (Hecke distribution relation).
   The formula is first calibrated against exact msinit symbols on 11a1. */
default(parisizemax,12*10^9); default(parisize,4*10^9); default(realprecision,19);
G=znstar(27,1); g=Mod(2,27);  /* generator of (Z/27)^* */
chis=[]; for(k=0,17, my(c=[k]); if(zncharisodd(G,c),next); if(zncharconductor(G,c)!=27,next); chis=concat(chis,[c]));
chival(c,a)=exp(2*Pi*I*chareval(G,c,a));  /* chi(a) as complex number */
tau(c)=sum(a=1,26, if(gcd(a,27)==1, conj(chival(c,a))*exp(2*Pi*I*a/27), 0));
Sval(E,c)={my(Om=ellbsd(E)*elltors(E)[1]^2/ellglobalred(E)[3]); tau(c)*lfun(lfuntwist(E,[G,c]),1)/Om};
recover(E)={my(S=vector(#chis,i,Sval(E,chis[i]))); vector(9,j, real(sum(i=1,#chis, chival(chis[i],4^(j-1))*S[i]))/9)};
print("primitive even characters mod 27: ",#chis);
/* ---- calibration on 11a1 (one real component, a_3=-1): compare primitive components with exact symbols ---- */
E1=ellinit([0,-1,1,-10,-20]); [M,xp]=msfromell(E1,1); Om1=ellbsd(E1)*25/5;
s0=2*lfun(E1,1)/Om1/mseval(M,xp,[0,oo]);
m11=vector(9,j, s0*mseval(M,xp,[4^(j-1)/27,oo]));
print("11a1 exact m_j (scaled) = ",m11);
{for(i=1,#chis, my(c=chis[i],lhs=sum(j=1,9,conj(chival(c,4^(j-1)))*m11[j]),rhs=Sval(E1,c)); print("11a1 chi=",c,"  sum conj(chi)m = ",lhs,"   tau L/Om = ",rhs,"  |diff|=",abs(lhs-rhs)));}
/* ---- 53295337.a1 ---- */
E=ellinit([1,-1,0,94,9]); print("a_2=",ellap(E,2)," a_3=",ellap(E,3)," #E(F2)=",ellcard(E,2)," #E(F3)=",ellcard(E,3));
t=getabstime(); m=recover(E); print("53295337.a1 recovered m_j = ",m,"   ms=",getabstime()-t);
print("rounded ",round(m)," max dist to integers ",vecmax(abs(m-round(m))));
