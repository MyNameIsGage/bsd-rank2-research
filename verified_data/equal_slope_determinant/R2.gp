E=ellinit([0,1,1,-2,0]);
witness(q)={forprime(r=2,97,if(q==r,next);my(a=ellap(E,r),d=a^2-4*r);if(kronecker(d,q)==-1,print([q,r,a,d]);return()));error("No witness");}
foreach([5,7,17,19,23,29,31],q,witness(q));
quit
