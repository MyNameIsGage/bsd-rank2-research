\\ Heights and binomial moments, with no horizontal digit input.
gram(C,B)=ellpadicheightmatrix(C,5,9,B)*[1,-ellpadics2(C,5,9)]~/log(6+O(5^12));
\\ The archive stores opposite-pair representatives a ascending, 5 not dividing a.
getPair(level,a)={
  my(m=5^level,b=a%m);
  b=min(b,m-b);
  if(b%5==0,error("nonunit disk"));
  paired[level][b-b\5];
};
run()={
  my(E=ellinit([1,-1,1,-8109,-279017]),F=ellinit([1,0,0,-607,5721]),S=msfromell(E,1));
  my(m0=mseval(S[1],S[2],[oo,0]),alpha=Mod(ellap(E,5),5),mass=vector(5));
  for(j=0,4,for(a=1,24,if(a%5 && Mod(a,25)^4==Mod(6,25)^(4*j),
    mass[j+1]+=alpha^-2*mseval(S[1],S[2],[oo,a/25])-alpha^-3*mseval(S[1],S[2],[oo,a/5]))));
  my(c0div=(1-1/alpha)^2*(m0/25),c2=sum(j=0,4,binomial(j,2)*mass[j+1]));
  my(G=gram(F,[[-10,109],[-28,45]]),h=Mod(lift(matdet(2*G)+O(5)),5),s0=c0div*h/c2);
  print("2834: full symbol, c0/25, c2, marked det H, t^2 ",[m0,lift(c0div),lift(c2),lift(h),lift(s0)]);
  E=ellinit([1,-1,0,-672055191,-6705708066275]); F=ellinit([1,-1,0,234,256]);
  my(A=[2,1,0;1,0,1;1,0,0],g=gram(E,[[-14967,7490]]),B=gram(F,[[2,26],[-1,5],[29,161]]));
  my(marked=2*A~*B*A, HH=Mod(lift(matdet(marked)+O(5)),5),rr=Mod(lift(g[1,1]+O(5)),5),mom);
  if(valuation(marked[1,1]-g[1,1],5)<1,error("marked rational line"));
  for(d=2,4,my(m=5^(d-1),n=5*m,aroot=2);
    if(ellap(E,5)!=2,error("unexpected trace"));
    while((aroot^2-2*aroot+5)%m,aroot+=5;if(aroot>=m,error("no unit root")));
    alpha=Mod(aroot,m);
    my(idx=vector(n),buckets=vector(m));
    for(j=0,m-1,idx[lift(Mod(6,n)^(4*j))]=j);
    for(a=1,(n-1)/2,if(a%5,buckets[idx[lift(Mod(a,n)^4)]+1]+=alpha^-d*getPair(d,a)-alpha^(-d-1)*getPair(d-1,a)));
    mom=vector(5,i,lift(sum(j=0,m-1,binomial(j,i-1)*buckets[j+1]))%m);
    print("196794 moments mod ",m," ",mom));
  my(s1=Mod(mom[2]/25,5)*HH/(Mod(mom[4],5)*rr));
  print("196794: c1/25, c3, marked det H, MW height, t^2 mod 5 ",[mom[2]/25,mom[4]%5,lift(HH),lift(rr),lift(s1)]);
  if(s0!=1 || s1!=4,error("vertical square check"));
  print("PASS");
};
iferr(run(),err,print(err);quit(1));
quit;
