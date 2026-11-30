\\ Kurihara numbers for two distinct ordinary Kolyvagin primes, using fresh PARI cusp symbols.
aux(E,q,limit)={
  my(k=0);
  forprime(l=2,limit,
    if(l%q==1 && l!=389 && (ellap(E,l)-2)%q==0,
       print([l,ellap(E,l),ellgroup(E,l)]);k++;if(k==5,break))
  );
};
mixed(M,S,q,l,t,g,u)={
  my(n=l*t, D=vector(l),F=vector(t), b=1,Z=matrix(q,q));
  if(znorder(Mod(g,l))!=l-1 || znorder(Mod(u,t))!=t-1,error("root"));
  for(j=0,l-2,D[b]=j%q;b=b*g%l);
  b=1;for(j=0,t-2,F[b]=j%q;b=b*u%t);
  for(a=1,n-1,if(a%l && a%t,Z[1+D[a%l],1+F[a%t]]+=mseval(M,S,[oo,a/n])));
  print(Vec(concat(Vec(Z~))));
};
