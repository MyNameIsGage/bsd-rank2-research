probe(p)={
  my(E=ellinit([0,1,1,-2,0]),M,S,n=p^2,a=ellap(E,p),iv=1/Mod(a,p),fine=vector(p),low=vector(p),N=389);
  [M,S]=msfromell(E,1); my(parent=vector(p-1,u,mseval(M,S,[oo,u/p])));
  for(u=1,n-1,if(u%p,
    my(z=lift(Mod(u,n)^(p-1)),j=1+lift(Mod(-(z-1)/p,p)));
    fine[j]+=mseval(M,S,[oo,u/n]);low[j]+=parent[u%p]));
  my(J=lift(Mod(-(lift(Mod(N,n)^(p-1))-1)/p,p)), comp=vector(4,k,lift(sum(j=0,p-1,binomial(j,k-1)*(iv^2*fine[j+1]-iv^3*low[j+1]))/2)));
  print("result ",[p,J,comp,sum(j=0,p-1,fine[j+1]!=fine[1+(-J-j)%p]),lift(Mod(-1-J/2,p)*comp[3])]);
  print("fine ",fine);print("parent ",low)
};
iferr(probe(139),e,print(e);quit(1));quit
