\\ Independent numerical normalization controls at 60 decimal digits.
default(realprecision,60);
E=ellinit([1,-1,0,-79,289]); N=ellglobalred(E)[1]; A=ellan(E,300000);

\\ Use complex Horner sums, a different truncation and two split heights.
four(a,m,z) = {
  my(q=exp(2*Pi*(I*a/m-z/(m*sqrt(N)))),u=lift(1/Mod(N*a,m)));
  my(qq=exp(2*Pi*(I*u/m-1/(z*m*sqrt(N)))),t=ceil(12*m*sqrt(N)*max(z,1/z)),s=0,w=0);
  forstep(i=t,1,-1,s=q*(s+A[i]/i); w=qq*(w+A[i]/i));
  real(s+w)/E.omega[1];
};

{
  for(i=1,2,
    d=[5,13][i];
    lhs=sum(a=1,d-1,kronecker(d,a)*four(a,d,1));
    rhs=sqrt(d)*ellL1(elltwist(E,d))/E.omega[1];
    if(abs(lhs-rhs)>10^-28 || round(rhs)!=32,error("twist"));
    print("D=",d," symbol sum ",lhs," twist L-value ratio ",rhs));
  foreach([[1,3],[1,9],[1,27],[10,27],[19,27],[1,7],[1,21]],pair,
    [a,m]=pair; z1=four(a,m,1); z2=four(a,m,3/2);
    if(abs(z1-z2)>10^-28 || abs(z1-round(z1))>10^-28,error("asymmetric check"));
    print(a,"/",m,"  ",z1,"  ",z2));
  print("DONE");
}
quit;
