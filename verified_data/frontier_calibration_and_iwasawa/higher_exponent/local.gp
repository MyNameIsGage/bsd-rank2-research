A=[0,0,1,-17034726259173,-27061436852750306309];E=ellinit(A);
print("geometry ",[E.disc,ellglobalred(E)[1],ellglobalred(E)[3],elltors(E)[1],ellap(E,5),ellrootno(E),ellrank(E)[1..2],factor(23569920000)]);
print("period ",E.omega);print("realroot ",polrootsreal(4*x^3+E.b2*x^2+2*E.b4*x+E.b6));
pair(l)={my(D=ellinit(A,l),h=ellcard(D),g=lift(znprimroot(l)),H=D.gen[1],T=ellmul(D,H,h/5),u=elltatepairing(D,T,H,5)^((l-1)/5),z=Mod(g,l)^((l-1)/5));print("local ",[l,h,D.cyc,g,lift(H),lift(T),lift(u),lift(z),znlog(u,z,5)]);};
forprime(l=2,100,if(E.disc%l && kronecker(ellap(E,l)^2-4*l,5)==-1,print("nonsquare ",[l,ellap(E,l)]);break));
pair(11);pair(41);print("PASS");quit;
