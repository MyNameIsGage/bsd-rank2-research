E=ellinit([0,-1,0,-2760,59344]); print(ellglobalred(E)[1..3], " disc ", E.disc, " tors ", elltors(E)[1], " a3 ", ellap(E,3));
g=ellsaturation(E,ellrank(E)[4],100); print(g);
for(n=6,10, my(B=ellpadicbsd(E,3,n), R=ellpadicregulator(E,3,n,g)); print(n," ",B[2]/R));
print(ellpadicbsd(E,5,8)[2]/ellpadicregulator(E,5,8,g));
print(ellpadicbsd(E,7,8)[2]/ellpadicregulator(E,7,8,g));
