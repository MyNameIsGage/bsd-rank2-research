\\ Fisher, Invariant theory for the elliptic normal quintic I, Example 6.7.
\\ Set x1=1 and order the other affine coordinates as x2,x3,x4,x5.
minors(X)={
  my(a=X[1],b=X[2],c=X[3],d=X[4],
     m12=-a+b,m13=1-d,m14=a-2*d,m15=a-c-d,
     m23=-1+a+b+2*d,m24=-a+c+d,m25=-1-a,m34=-1+a+c,m35=b+c);
  [m12-m14*m25+m15*m24,m13-m14*m35+m15*m34,m23-m24*m35+m25*m34,
   m12*m35-m13*m25+m15*m23,m12*m34-m13*m24+m14*m23]
};
jacobian(X)={
  my(J=matrix(3,4));
  for(j=1,4,my(e=vector(4));e[j]=1;
    J[,j]=((minors(X+e)-minors(X-e))/2)[1..3]~);
  J
};
one(p)={
  my(x0=[],cols=[],det0=0);
  for(a=0,p-1,for(c=0,p-1,for(d=0,p-1,
    my(b=(a-(a-2*d)*(1+a)+(a-c-d)^2)%p,X=[a,b,c,d]);
    if(minors(X)*Mod(1,p)!=[0,0,0,0,0],next);
    my(J=jacobian(X));
    for(i=1,4,my(K=select(j->j!=i,[1,2,3,4]),delta=matdet(vecextract(J,7,K))%p);
      if(delta,x0=X;cols=K;det0=delta;break(4)))
  )));
  if(!#x0,error("no smooth chart point"));
  my(X=x0);
  for(h=1,3,
    my(J=vecextract(jacobian(X),7,cols)*Mod(1,p),v=-(minors(X)[1..3]~/p^h)*Mod(1,p),correction=lift(J^-1*v));
    for(i=1,3,X[cols[i]]+=p^h*correction[i]);
    if(minors(X)*Mod(1,p^(h+1))!=[0,0,0,0,0],error("Pfaffian lift"))
  );
  print("[p, chart point, Jacobian columns, minor, chart point mod p^4, five residuals] ",[p,x0,cols,det0,X,lift(minors(X)*Mod(1,p^4))])
};
run()={
  if(target!=2834,error("specific printed curve at 2834"));
  print("PARI ",version());
  one(5);one(109);
  print("PASS")
};
iferr(run(), err, print(err); quit(1));
quit;
