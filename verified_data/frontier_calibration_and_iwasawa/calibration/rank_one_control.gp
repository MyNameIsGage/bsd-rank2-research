\\ Positive log and positive plus symbol on two ordinary rank-one curves.
single(A,P,q)={
  my(E=ellinit(A),N=ellglobalred(E)[1],M,S,l=0,h,w,x);
  [M,S]=msfromell(E,1);
  forprime(t=3,10000,if(t%q==1 && N%t && (t+1-ellap(E,t))%q==0,
    my(F=ellinit(A,t));
    if(sum(j=1,#F.cyc,F.cyc[j]%q==0)!=1,next);
    w=weight(E,q,t);h=w[2]/q;
    x=elllog(F,ellmul(F,P,h),w[5],q);
    if(x,l=t;break)));
  if(!l,error("no transverse prime"));
  my(g=w[3],logs=vector(l),z=1,y=0,ci=if(E.disc>0,2,1));
  for(i=0,l-2,logs[z]=i%q;z=z*g%l);
  for(a=1,(l-1)/2,y+=2*logs[a]*mseval(M,S,[oo,a/l]));
  [l,q,ellap(E,q),w[7],x,ci,y,ellglobalred(E)[3],elltors(E)[1],lift(Mod(y/ci,q)/(w[7]*x^2))];
};
