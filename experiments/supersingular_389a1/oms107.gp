\\ A deliberately capped standalone benchmark, no theta data used.
default(parisizemax,1500000000);
{
E=ellinit([0,1,1,-2,0]); p=107;
[M,S]=msfromell(E,1);
print("PARI ",version()," N=389 p=107 n=3 flag=1 max=",default(parisizemax));
t=getwalltime();
iferr(U=mspadicinit(M,p,3,1); print("init_ms=",getwalltime()-t);
      V=mspadicmoments(U,S); print("moments_cumulative_ms=",getwalltime()-t);
      F=mspadicseries(V); print("OMS_DONE ",F),
      e,print("OMS_STOP ",e));
print("elapsed_ms=",getwalltime()-t);
}
quit
