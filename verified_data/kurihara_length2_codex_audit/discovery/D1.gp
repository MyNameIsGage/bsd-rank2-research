row(E,P,Q,l,q,en)={my(F=ellinit(E.a1*[1,0,0,0,0]+[0,E.a2,E.a3,E.a4,E.a6],l),n=ellcard(F),g,A,B);if(n%en,return([]));g=ellgroup(F);if(#g==2&&g[2]%q==0,return([]));A=ellmul(F,P,n/q);B=ellmul(F,Q,n/q);if(A==[0],return([l,n,0,if(B==[0],0,1)]));return([l,n,1,elllog(F,B,A,q)]);}
scan(E,P,Q,q,en,k)={my(v=List(),r);forprime(l=2,2000000,if(l==q||E.disc%l==0||l%en!=1,next);r=row(E,P,Q,l,q,en);if(#r,listput(v,r));if(#v==k,break));print([q,en,Vec(v)]);}
E=ellinit([1,-1,0,94,9]);scan(E,[0,3],[8,31],3,3,12);
E=ellinit([0,1,1,-2,0]);scan(E,[0,0],[1,0],3,3,8);scan(E,[0,0],[1,0],5,25,18);
quit
