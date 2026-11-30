\\ Run with working directory verified_data/nontrivial_sha/q3.
\\ This certificate takes two explicit algebraic units as its inputs.
\\ It does not compute unit or ideal class groups.
default(parisizemax,"900M");
E=ellinit([1,-1,0,94,9]); print("PARI ",version());
if(E.disc!=-53295337 || ellglobalred(E)[1]!=53295337 || ellglobalred(E)[3]!=1,error("global input"));
if(ellrank(E)[1..2]!=[2,2] || elltors(E)[1]!=1,error("rank/torsion"));
if(!ellisoncurve(E,[0,3]) || !ellisoncurve(E,[8,31]),error("rational points"));
if(ellcard(ellinit([1,-1,0,94,9],3))!=4,error("local group at 3"));
a=1501; b=2078;
f=y^8-4*y^7+7*y^6-7*y^5+1693*y^4-3379*y^3+6040*y^2-4351*y-236639;
if(!polisirreducible(f),error("reducible torsion algebra"));
K=nfinit(f); U=Mod(y,f); w=2*U-1; X=w^2/3; Y=(3*X^2+a)/(2*w);
if(Y^2!=X^3+a*X+b || (3*X^2+a)^2!=12*X*Y^2,error("generic flex"));
if((1+(3*X^2+a)/(2*Y))/2!=U,error("torsion generator"));
F_P=24-Y-w*(-1-X); F_Q=280-Y-w*(31-X);
pr=idealprimedec(K,3); if(#pr!=1 || pr[1].e!=8 || pr[1].f!=1,error("factorization at 3"));
if(nfislocalpower(K,pr[1],F_P,3),error("local generator vanished"));
read("explicit_elements.gp");
Bpol=z^8+162*a*z^4-2916*b*z^2-2187*a^2;
if(!polisirreducible(Bpol),error("reducible line algebra"));
B=nfinit(Bpol); m=Mod(z,Bpol)/3; t=-(m^4+a)/(2*m);
cubic=x^3-m^2*x^2+(m^4+2*a)*x-a^2/(3*m^2);
xline=Mod(x,cubic); yline=m*xline+t; uline=(1+(3*xline^2+a)/(2*yline))/2;
if(yline^2!=xline^3+a*xline+b || subst(f,y,uline)!=0,error("incidence algebra"));
verify(v,j)={my(n,h);if(idealhnf(K,v)!=matid(8),error("nonunit ideal"));if(v*subst(lift(v),y,1-U)!=1,error("inverse-pair norm"));n=norm(subst(lift(v),y,uline));if(!nfeltispower(B,n,3,&h) || nfbasistoalg(B,h)^3!=n,error("affine-line norm"));if(!nfislocalpower(K,pr[1],v/F_P^j,3),error("local condition at 3"));print("Unit ideal, inverse-pair norm 1, affine-line cube root, and local Kummer exponent ",j," verified.");};
verify(A1,1); verify(A2,2);
print("Lower-certificate arithmetic verified.");
quit
