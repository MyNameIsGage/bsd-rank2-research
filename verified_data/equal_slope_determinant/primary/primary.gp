\\ Inputs: PROBE_Q, PROBE_COUNT (first accepted primes), PROBE_MODE.
\\ Local coordinates are in the ordered rational basis P,Q.
localdatum(E,q,l) = {
  my(G=ellinit(E[1..5],l), z=Mod(1,l), d=ellcard(G), P=[0*z,0*z],Q=[z,0*z]);
  if(valuation(d,q)!=1,return([]));
  my(k=d/q, A=ellmul(G,P,k),B=ellmul(G,Q,k), R=if(A==[0],Q,P),U=if(A==[0],B,A));
  if(U==[0],return([]));
  my(X=if(A==[0],[0,1],[1,if(B==[0],0,elllog(G,B,U,q))]));
  if(ellmul(G,U,X[1])!=A || ellmul(G,U,X[2])!=B,error("bad slope"));
  my(g=2);while(znorder(g*z)!=l-1,g++);
  my(ex=(l-1)/q,Z=(g*z)^ex, T=elltatepairing(G,U,R,q)^ex);
  my(h=0);while(h<q && Z^h!=T,h++);
  if(h==0 || h==q,error("singular reduced pairing"));
  [l,d,g,X[1],X[2],h,lift(T)]
};
logtable(l,g,q) = {
  my(D=vector(l),b=1);
  for(j=0,l-2,D[b]=j%q;b=b*g%l);
  D
};
mixed(M,S,q,A,B) = {
  my(l=A[1],t=B[1],n=l*t,L=logtable(l,A[3],q),H=logtable(t,B[3],q),total=0);
  for(a=1,(n-1)\2,
     my(u=a%l,v=a%t);
     if(u && v && L[u] && H[v],total+=2*L[u]*H[v]*mseval(M,S,[oo,a/n]))
  );
  if(denominator(total)!=1,error("nonintegral sum"));
  total
};
probe(q,count,mode) = {
  my(E=ellinit([0,1,1,-2,0]),M,S,pr=List(),row);
  [M,S]=msfromell(E,1);
  print("version ",version());
  forprime(l=2,5000,
    if(l%q==1 && l!=389,
      row=localdatum(E,q,l);
      if(#row,listput(pr,row);print("local ",row);if(#pr==count,break))
    )
  );
  if(#pr<count,error("sample too small"));
  if(mode=="table",
    my(table=vector(390));
    for(i=0,388,table[i+1]=mseval(M,S,[0,if(i==0,oo,-1/i)]));
    table[390]=mseval(M,S,[oo,0]);
    if(denominator(table)!=1,error("nonintegral projective symbol table"));
    print("table ",table);
  ,
    for(j=2,#pr,for(i=1,j-1,
       my(H=mixed(M,S,q,pr[i],pr[j]));print("pair ",[pr[i][1],pr[j][1],H,H%q])
    ));
  );
  print("done")
};
iferr(probe(eval(getenv("PROBE_Q")),eval(getenv("PROBE_COUNT")),getenv("PROBE_MODE")),e,print("failed ", e);quit(1));
quit(0)
