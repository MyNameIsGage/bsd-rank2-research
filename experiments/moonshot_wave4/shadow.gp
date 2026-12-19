\\ Can one prove the observed factor 2 on *all* 1058 modular symbols?
setrand(1);
{
my(E=ellinit([1,-1,0,-332311,-73733731]),F=ellinit([1,0,1,0,2]));
my(A=msfromell(E,1),B=msfromell(F,1),P=mspathgens(A[1])[1]);
if(P!=mspathgens(B[1])[1],error("generators"));
my(V=mseval(A[1],A[2]),W=mseval(B[1],B[2]));
if(#V!=#P || #W!=#P || max(E.disc,F.disc)>=0,error("normalization"));
print("generator count and denominators ",[#P,denominator(V),denominator(W)]);
print("E ",V);print("F ",W);
print("nonzero mod 5 on F ",#select(x->x%5!=0,W));
print("mismatches for E-2F ",#select(x->x%5!=0,V-2*W));
}
{
my(E=ellinit([1,-1,0,-672055191,-6705708066275]),F=ellinit([1,-1,0,234,256]));
my(N=196794,M=N/6*(3/2)*(4/3)*(14/13)*(30/29));
if(ellglobalred(E)[1]!=N || ellglobalred(F)[1]!=N,error("N"));
my(D=ellan(E,M)-ellan(F,M));
print("196794 Sturm bound, mismatches ",[M,#select(x->x%5!=0,D)]);
for(i=1,2,my(A=if(i==1,E,F)); print("rank, torsion, Tam, v13(disc), a5, a7 ",[ellrank(A)[1..2],elltors(A)[1],ellglobalred(A)[3],valuation(A.disc,13),ellap(A,5),ellap(A,7)]))
}
{
my(E=ellinit([1,-1,0,-79,289]),qs=[2,3,5,7,157],ps=[3,5,3,5,11]);
for(i=1,#qs,my(p=ps[i],q=qs[i],a=ellap(E,p));print("234446 q p ap roots ",[q,p,a,polrootsmod(x^2-a*x+p,q)]));
print("a157 ",ellap(E,157));
}
print("END-SHADOW");
