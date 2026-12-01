\\ E(F_l)[q] and E(F_l)/q have one dimension on the tested list.
audit(p) = {
  my(accepted=0);
  forprime(l=2,1000000,
    if(l==389 || l%p!=1,next);
    my(F=ellinit([0,1,1,-2,0],l),d=ellcard(F));
    if(d%p,next);
    my(G=ellgroup(F,,1),cyc=G[2],H=G[3][1]);
    if(#select(o->o%p==0,cyc)!=1,error("noncyclic q-torsion in grid"));
    my(T=ellmul(F,H,d/p),A=ellmul(F,[0,0],d/p),B=ellmul(F,[1,0],d/p));
    if(T==[0] || ellmul(F,T,p)!=[0], error("local generator order"));
    my(x=-1,y=-1);
    for(k=0,p-1,my(U=ellmul(F,T,k));if(U==A,x=k);if(U==B,y=k));
    if(x<0 || y<0,error("discrete log"));
    my(g=2);while(znorder(Mod(g,l))!=l-1,g++);
    my(e=(l-1)/p,z=Mod(g,l)^e,t=elltatepairing(F,T,H,p)^e,b=znlog(t,z,p));
    if(!b || z^b!=t,error("pairing normalization"));
    print("L ",[p,l,l+1-d,cyc,g,lift(H),lift(T),x,y,b,lift(t)]);
    accepted++; if(accepted==8,break)
  );
  if(accepted!=8,error("scan exhausted"))
};
run()={
  print("version ",version());
  foreach([17,19,23,29,31],p,audit(p));
};
iferr(run(),err,print("error ",err);quit(1));
quit(0)
