E=ellinit([0,-1,0,-263,-224]); g=ellrank(E)[4]; print(ellap(E,2)," ",ellap(E,3)," ",ellglobalred(E)[1]);
iferr(print(ellpadicregulator(E,2,8,g)),e,print("p2 err ",e));
iferr(print(ellpadicregulator(E,3,8,g)),e,print("p3 err ",e));
E=ellinit([1,-1,0,94,9]); g=[[0,3],[8,31]]; print(ellap(E,3));
iferr(print(ellpadicregulator(E,3,8,g)),e,print("ss err ",e));
iferr(print(ellpadicbsd(ellinit([0,0,1,-1,0]),3,6)),e,print("bsd err ",e));
