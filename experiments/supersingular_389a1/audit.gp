\\ Scale certification and a logically separate p-adic BSD diagnostic.
\\ Run after layers.gp. No coefficient from the theta calculations enters this file.
must(ok,msg)=if(!ok,error(msg));
{
E=ellinit([0,1,1,-2,0]); [M,S]=msfromell(E,1);
Id=matid(msdim(M));
A=mshecke(M,2)+2*Id; B=msstar(M)-Id;
J=matconcat([A;B]);
must(ellap(E,2)==-2 && J*S==0 && matrank(J)==msdim(M)-1,"eigenline");
v=concat(vector(389,i,mseval(M,S,[0,if(i==1,oo,-1/(i-1))])),[mseval(M,S,[oo,0])]);
must(content(v)==1 && denominator(v)==1,"primitive Manin lattice");
print("dim=",msdim(M)," rank(T2+2)=",matrank(A)," joint rank=",matrank(J)," primitive content=",content(v));
D=5; Z=ellinit(elltwist(E,D)); N=ellglobalred(Z)[1];
must(N==9725 && ellrootno(Z)==1 && 98^2<N && N<99^2,"twist setup");
\\ 3.14 < pi < 22/7, so 2*pi/sqrt(N) lies strictly between xl and xu.
xl=2*314/100/99; xu=2*22/7/98;
lo=1-xu; hi=1-xl+xl^2/2;
u=ellan(Z,150);
lower=2*(sum(n=1,#u,u[n]*if(u[n]>0,lo,hi)^n/n)-2*hi^(#u+1)/(1-hi));
tw=sum(a=1,D,kronecker(D,a)*mseval(M,S,[oo,a/D]));
must(0<lo && lo<hi && hi<1 && lower>0 && tw==8,"sign");
print("twist N=",N," root=",ellrootno(Z)," L(E_5,1) > ",floor(lower*1000),"/1000"," twist symbol=",tw);
p=107; h=log(1+p+O(p^14)); F=[0,-p;1,0];
R=ellpadicregulator(E,p,10,[[0,0],[1,0]])~/h^2;
Q=p*(matid(2)-F/p)^2*R*ellglobalred(E)[3]/elltors(E)[1]^2;
must(padicprec(Q[1],p)>=2 && padicprec(Q[2],p)>=2,"height precision");
print("diagnostic only: assuming BSD scaling and Sha order 1, full signed mod p^2");
print("PREDICT ",lift(Mod([lift(Q[1]),-lift(Q[2])],p^2)));
print("PASS audit");
}
quit
