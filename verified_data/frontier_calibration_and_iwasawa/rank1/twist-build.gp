E=ellinit([1,-1,0,-672055191,-6705708066275]); T=ellminimalmodel(elltwist(E,-3)); print("twist ",[T[1..5],ellglobalred(T)[1],T.omega]);
[M,v]=msfromell(T,-1); print("dimension ",msdim(M)); writebin("cache/twist.bin",[M,v]); print("PASS"); quit;
