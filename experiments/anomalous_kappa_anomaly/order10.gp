\\ Exhaust the normalized short lifts modulo 125 using PARI division polynomials.
\\ No height data and no assumption about global ranks is used here.
{
  count=0; split=0; adjusted=0;
  for(i=0,24,
    b=5*i; E=ellinit([0,0,0,-2,b]);
    pol5=elldivpol(E,5); num5=ellxn(E,5)[1];
    for(j=0,24,
      xx=1+5*j; f=xx^3-2*xx+b;
      g=3*xx^4-12*xx^2+12*b*xx-4;
      h=xx^6-10*xx^4+20*b*xx^3-20*xx^2+8*b*xx-8*b^2+8;
      v=subst(pol5,'x,xx); a=subst(num5,'x,xx);
      if(v!=32*f^2*h-g^3 || (v-b)%25 || a%5!=4,error("division polynomials"));
      count++;
      if(b%25==0,
        split++; d=b/25;
        if((v/25-1-2*j-d)%5,error("linearization"));
        if(v%125==0,
          adjusted++;
          if((j-2*(1+d))%5 || (a+1+75*d)%125,error("numerator"))))));
  if([count,split,adjusted]!=[625,125,25],error("lift counts"));
  print("short lifts=",count,", split=",split,", adjusted=",adjusted);
}
quit;
