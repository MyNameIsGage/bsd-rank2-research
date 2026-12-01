E=ellinit([0,1,1,-2,0]);
ED=ellinit([0,-7,7,-98,-98]);
T=[16,22]; A=[0,0]; B=[1,0];
/* A nonzero (#C/q)-multiple proves local indivisibility. Also test actual
   divisibility by solving x([q]V)=x(U) and checking both signs. */
has_preimage(C,U,q,r)=
{
  if(U==[0],return(1));
  my(f=ellxn(C,q),xs=polrootsmod(lift(f[1]-U[1]*f[2]),r));
  for(i=1,#xs,foreach(ellordinate(C,xs[i]),v,if(ellmul(C,[xs[i],v],q)==U,return(1))));
  0;
}
local_rows(b,q)=
{
  my(C=ellinit(E,b),Ctw=ellinit(ED,b),Tred=lift([Mod(T[1],b),Mod(T[2],b)]),ur=[]);
  print("b=",b," q=",q," inert=",kronecker(-7,b)," a_b=",ellap(E,b)," v_q(b+1)=",valuation(b+1,q)," v_q(a_b)=",valuation(ellap(E,b),q));
  print("  #twist=",ellcard(Ctw)," order(T)=",ellorder(Ctw,Tred)," [#twist/q]T=",lift(ellmul(Ctw,Tred,ellcard(Ctw)/q)), " T has q-preimage=",has_preimage(Ctw,Tred,q,b));
  for(i=0,q-1,for(j=0,q-1,if((i||j) && has_preimage(C,elladd(C,ellmul(C,A,i),ellmul(C,B,j)),q,b),ur=concat(ur,[[i,j]]))));
  print("  rational kernel nonzero vectors: ",ur);
}
local_rows(5,3);
local_rows(17,3);
local_rows(41,3);
local_rows(19,5);
local_rows(419,5);
local_rows(349,5);
run_red(r)=
{
  my(C=ellinit(E,r),n=ellcard(C),rs=polrootsmod(pol,r));
  if(kronecker(-7,r)!=1 || #rs!=5 || n%5 || poldisc(pol)%r==0,error("inadmissible detector"));
  my(nz=0);
  for(i=1,#rs,
    my(ys=ellordinate(C,rs[i])); if(#ys!=2,error("missing sign"));
    foreach(ys,v,my(P=[rs[i],v],win=!has_preimage(C,P,5,r)); nz+=win;
      if(r==809,print("  r=809 P=",lift(P)," [160]P=",lift(ellmul(C,P,160))," has 5-preimage=",!win))));
  print("r=",r," order=",n," num roots=",#rs," nondivisible signs=",nz,"/",2*#rs);
}
foreach([809,991,1093,1619,1723,2153,2377,2473],r,run_red(r));
