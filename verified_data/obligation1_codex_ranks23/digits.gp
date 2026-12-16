E=ellinit([0,1,1,-2,0]); P=[0,0]; Q=[1,0]; S=elladd(E,P,Q);
[M,s]=msfromell(E,1);
c2(q,a)={
  my(h=0,u=Mod(1,q^2));
  for(b=1,q^2-1,if(b%q,
    my(j=(-(lift(Mod(b,q^2)^(q-1))-1)/q)%q);
    u*=Mod(b,q^2)^((mseval(M,s,[oo,b/q^2])*(j-1))%q);
    h+=binomial(j,2)*(a*mseval(M,s,[oo,b/q^2])-mseval(M,s,[oo,b/q]))));
  my(c=lift(Mod(h,q)/(2*a^3)),F=(lift(u^(q-1))-1)/q);
  if((4*a^2*c+F)%q,error("product"));
  c
};
regcheck(q)={
  my(a=ellap(E,q),m=q+1-a,R=ellpadicregulator(E,q,5,[P,Q])/log(1+q+O(q^6))^2);
  if(padicprec(R,q)<2,error("precision"));
  my(F=if(q<100,vector(3,i,my(A=numerator(ellmul(E,[P,Q,S][i],m)[1]));(lift(Mod(A,q^2)^(q-1))-1)/q),[]));
  print([q,a,F,lift(R)%q^2,if(q<100,c2(q,a),-1),if(q<100,ellpadiclambdamu(E,q),[])]);
};
forprime(q=5,47,if(ellap(E,q)%q && ellcard(E,q)%q,regcheck(q)))
regcheck(16231)
