E=ellinit([0,1,1,-2,0]); P=[0,0]; Q=[1,0];
row(q,l)={my(F=ellinit([0,1,1,-2,0],l),d=ellcard(F),A,B,g); if(d%q,return([]));g=ellgroup(F);if(#g>1&&g[2]%q==0,return([]));A=ellmul(F,P,d/q);B=ellmul(F,Q,d/q);if(A==[0],if(B==[0],return([]),return([0,1])));return([1,lift(elllog(F,B,A,q))]);}
test(q)={my(u=[],v=[],L,M);forprime(l=2,2000000,if(l==389||l==q||l%q!=1,next);my(r=row(q,l));if(#r==0,next);if(#u==0,u=r;L=l;next);if((u[1]*r[2]-u[2]*r[1])%q,v=r;M=l;break));if(#v==0,error("No transverse partner"));print([q,ellap(E,q),L,u,M,v]);}
print(["discriminant",E.disc,"j",E.j]);foreach([5,7,17,19,23,29,31],q,test(q));
quit
