default(parisizemax,12*10^9); default(parisize,4*10^9); default(realprecision,19);
G=znstar(27,1); E=ellinit([1,-1,0,94,9]); t=getabstime();
L=lfuntwist(E,[G,[2]]); print(lfunparams(L)); v=lfun(L,1); print(v," ms=",getabstime()-t);
