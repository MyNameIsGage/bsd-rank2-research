\\ Independent central-twist check for the first eligible r at q=5 on 389a1.
default(realprecision, 38);
default(parisize, 160000000);
{
  my(E=ellinit([0,1,1,-2,0]), r=13001, g=3, q=5, N=389, B=2100000);
  my(b=[2,12,-28,12,2], G=znstar(r,1), chi=[(r-1)/q], zeta=exp(2*Pi*I/q));
  if(chareval(G,chi,g)!=1/q || chareval(G,chi,-1)!=0, error("character orientation"));
  my(beta=exp(-2*Pi/(r*sqrt(N))), a=ellan(E,B), weights=vector(q), logs=vector(r), x=1);
  for(j=0,r-2, logs[x]=j%q; x=x*g%r);
  my(power=1);
  for(n=1,B, power*=beta; if(n%r, weights[1+logs[n%r]]+=a[n]*power/n));
  my(u=sum(j=0,q-1,weights[j+1]*zeta^j));
  my(tau=znchargauss(G,chi), eps=conj(zeta^logs[N]*tau^2/r));
  my(value=conj(u)+eps*u, lhs=sum(j=0,q-1,b[j+1]*zeta^j), rhs=tau*value/E.omega[1]);
  my(bound=abs(tau)/E.omega[1]*4*beta^(B+1)/(1-beta));
  print("r = ",r,", generator = ",g,", bins = ",b);
  print("DFT = ",lhs);
  print("central twist L(E,bar(chi),1) = ",value);
  print("Gauss-weighted central twist / component period = ",rhs);
  print("absolute discrepancy = ",abs(lhs-rhs));
  print("two-series truncation bound, numerical evaluation = ",bound);
  if(abs(lhs-rhs)>1e-11 || bound>1e-12, error("failed twist comparison"));
}
{
  my(models=[[0,1,1,-2,0],[1,-1,0,94,9]], E, components);
  for(i=1,#models,
    E=ellinit(models[i]); components=1+(E.disc>0);
    print("Delta = ",E.disc,", components = ",components,", full real period = ",components*E.omega[1]));
}
quit(0)
