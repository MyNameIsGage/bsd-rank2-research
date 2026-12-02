default(parisizemax, 12000000000);
E=ellinit([0,1,1,-2,0]); [M,phi]=msfromell(E,1);
foreach([17,29,43,61], p, t=getwalltime(); W=msinit(389*p,2,1); t1=getwalltime()-t; d=msdim(W); W=0; t=getwalltime(); Wp=mspadicinit(M,p,4,0); t2=getwalltime()-t; print("p=",p," level=",389*p," msinit_ms=",t1," dim=",d," mspadicinit(n=4)_ms=",t2," stack_bytes=",getstack()); Wp=0);
quit
