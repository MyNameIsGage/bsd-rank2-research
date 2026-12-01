A=[1,-1,0,-672055191,-6705708066275]; E=ellinit(A);
print("model ",A); print("basic ",[ellglobalred(E)[1],E.disc,ellglobalred(E)[3],elltors(E)[1],ellap(E,5),ellrootno(E)]);
print("selmer2_rank_interval ",ellrank(E)[1..2]);
forprimestep(l=11,1000,10,if(E.disc%l && (l+1-ellap(E,l))%5==0,print("aux ",[l,ellgroup(ellinit(A,l)),lift(znprimroot(l))])));
for(d=-250,250,if(d && isfundamental(d),my(B=ellminimalmodel(elltwist(E,d)));if(ellglobalred(B)[1]<10000,print("twist ",[d,ellglobalred(B)[1],B[1..5],B.disc]))));
print("period ",[E.omega,ellbsd(E)]);
print("PASS");quit;
