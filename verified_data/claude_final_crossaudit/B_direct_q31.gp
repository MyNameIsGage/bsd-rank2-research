Q=31;
/* direct (lambda,mu) on the minimal D=-7 twist model, conductor 19061; q passed as Q */
default(parisizemax,8*10^9); default(parisize,2*10^9);
Et=ellinit([0,-1,1,-114,-302]); t=getabstime();
print("q=",Q," twist direct:",ellpadiclambdamu(Et,Q)," ms=",getabstime()-t);
