\\ The four levels have relative degrees 5,4,3,2. The fifth root is the remaining linear root.
towerRoots(fc,vs)={
  my(roots=vector(5));
  for(i=1,4,my(t=vs[i],q=Polrev(fc,t));
    for(j=1,i-1,my(qr=divrem(q,t-roots[j],t));if(qr[2]!=0,error("root tower"));q=qr[1]);
    roots[i]=Mod(t,q));
  roots[5]=-fc[5]-sum(i=1,4,roots[i]);
  if(subst(Polrev(fc,vs[4]),vs[4],roots[5])!=0,error("last root"));roots;
};

coordsInTower(u,dims,vs)={
  if(!#vs,return([u]));
  my(n=#vs,v=vs[n],d=dims[n],isv=(type(u)=="t_POLMOD" && variable(u)==v),a=if(isv,lift(u),u));
  concat(vector(d,i,coordsInTower(if(isv,polcoef(a,i-1,v),if(i==1,a,0)),dims[1..n-1],vs[1..n-1])));
};

packVector(c)={my(d=denominator(content(c)));[d,Vec(c*d)]};

orbitOne(fc,ac)={
  my(v0=varlower("s0"),vs=[v0]);for(i=1,3,vs=concat(vs,varhigher(Str("s",i),vs[i])));
  my(R=towerRoots(fc,vs),E=ellinit([1,-1,1,-8109,-279017]),dims=[5,4,3,2]);
  my(diff=(r,s)->vector(2,k,sum(i=0,4,sum(j=0,3,ac[k][2][1+i+5*j]*r^i*s^j))/ac[k][1]));
  my(A=vector(5,i,diff(R[i],R[i%5+1])),S=[0],H=matrix(5,5));
  for(i=1,5,if(!ellisoncurve(E,A[i]),error("first difference off elliptic curve"));S=elladd(E,S,A[i]);
    my(P=ellneg(E,A[i]));H[i,]=[1,P[1],P[2],P[1]^2,P[1]*P[2]]);
  if(S!=[0] || #Set(A)!=5,error("first differences orbit"));
  my(ker=matker(H));if(matsize(ker)[2]!=1 || !ker[5,1],error("first orbit function kernel"));
  my(c=-ker[,1]/ker[5,1]);if(H*c!=vector(5)~,error("first function divisor"));
  my(w=sum(i=1,5,R[i]*R[i%5+1]^2),v=1,B=matrix(120,24));
  for(i=1,24,B[,i]=coordsInTower(v,dims,vs)~;v*=w);
  my(piv=Vec(matindexrank(B)[1]));if(#piv!=24,error("orbit invariant degree"));
  my(Bi=vecextract(B,piv,[1..24])^-1,getco=p->Bi*vecextract(coordsInTower(p,dims,vs)~,piv));
  my(pc=concat(Vec(-getco(v)),1));if(subst(Polrev(pc),x,w)!=0,error("fixed field relation"));
  my(delta=prod(i=1,4,prod(j=i+1,5,R[i]-R[j]))/sqrtint(poldisc(Polrev(fc))/13));
  if(delta^2!=13,error("sign quadratic"));
  my(vals=concat(Vec(c),[delta]),cc=vector(6,i,getco(vals[i])));
  for(i=1,6,if(B*cc[i]!=coordsInTower(vals[i],dims,vs)~,error("invariant descent")));
  [pc,apply(packVector,cc)];
};

normScalar(g,c,K4,f,tc)={
  my(w=Mod('z,Polrev(g,'z)),atw=r->subst(Polrev(r[2],'z),'z,w)/r[1],F=apply(atw,c),d=F[6]);
  my(q='y^2-(d+1)*'y/2+50*d+217,b=Mod('y,q),a=Mod('x,Polrev(f,'x)*b^0));
  if(d^2!=13 || subst(Polrev(K4,'y),'y,b)!=0,error("quartic gluing"));
  my(T=vector(2,k,sum(i=0,4,sum(j=0,3,tc[k][2][1+i+5*j]*a^i*b^j))/tc[k][1]));
  if(!ellisoncurve(ellinit([1,-1,1,-8109,-279017]),T),error("second argument field error"));
  my(vals=[1,T[1],T[2],T[1]^2,T[1]*T[2]],ft=sum(i=1,5,F[i]*vals[i]));
  if(ft==0,error("orbit function vanishes at second cocycle"));
  my(n=1/ft,out=packVector(coordsInTower(n,[24,2,5],['z,'y,'x])));
  my(back=sum(i=0,4,sum(j=0,1,sum(k=0,23,out[2][1+k+24*j+48*i]*w^k*b^j*a^i)))/out[1]);
  if(back*ft!=1,error("exported scalar inverse"));out;
};

chordProduct(E,A,T,Z)={
  my(S=[0],ans=1);
  for(i=1,5,my(B=A[i],P=ellsub(E,Z,S),D=elladd(E,B,T));
    if(P==[0] || D==[0] || T[1]==B[1],return([]));
    my(m=(T[2]-B[2])/(T[1]-B[1]),l=P[2]-B[2]-m*(P[1]-B[1]),v=P[1]-D[1]);
    if(!l || !v,return([]));ans*=v/l;S=elladd(E,S,B));
  if(S!=[0],error("translated chord period"));[ans];
};

normControls(fc,ac,g,c,K4,f,tc,scalar)={
  my(out=List(),skip=scalar[1]*prod(i=1,6,c[i][1])*prod(i=1,2,ac[i][1]*tc[i][1]));
  forprime(p=137,1000000,
    if(!(skip%p),next);
    my(R=polrootsmod(Polrev(fc),p));if(#R!=5,next);
    my(aa=polrootsmod(Polrev(f),p));if(#aa!=5,next);
    my(w=sum(i=1,5,R[i]*R[i%5+1]^2),F=apply(r->subst(Polrev(r[2]),x,w)/r[1],c),d=F[6]);
    if(subst(Polrev(g),x,w)!=0 || d^2!=13,error("fixed field at finite control"));
    my(bb=polrootsmod(x^2-(1+d)*x/2+50*d+217,p));if(#bb!=2,next);
    my(a=aa[1],b=bb[1],T=vector(2,k,sum(i=0,4,sum(j=0,3,tc[k][2][1+i+5*j]*a^i*b^j))/tc[k][1]));
    my(embedded=sum(i=0,4,sum(j=0,1,sum(k=0,23,scalar[2][1+k+24*j+48*i]*w^k*b^j*a^i)))/scalar[1]);
    my(E=ellinit([1,-1,1,-8109,-279017],p),A=vector(5,h,vector(2,k,sum(i=0,4,sum(j=0,3,ac[k][2][1+i+5*j]*R[h]^i*R[h%5+1]^j))/ac[k][1])));
    if(!ellisoncurve(E,T),error("cocycle at finite control"));
    my(samples=List());for(x0=1,200,my(yy=ellordinate(E,x0));if(#yy,listput(samples,[Mod(x0,p),yy[1]]);if(#samples>=12,break)));
    my(tests=List());foreach([T,samples[1]],U,
      my(ft=F[1]+F[2]*U[1]+F[3]*U[2]+F[4]*U[1]^2+F[5]*U[1]*U[2],zs=List());
      if(!ft,next);foreach(samples,Z,my(v=chordProduct(E,A,U,Z));if(!#v,next);
        if(v[1]*ft!=1 || (U==T && embedded!=v[1]),error("reciprocal chord norm mismatch at ",p));
        listput(zs,[lift(Z),lift(v[1])]);if(#zs==2,break));
      if(#zs==2,listput(tests,[lift(U),lift(ft),Vec(zs)])));
    if(#tests==2,listput(out,[p,Vec(lift(R)),lift(w),lift(d),lift(b),lift(a),lift(embedded),Vec(tests)]));
    if(#out==3,break));
  if(#out!=3,error("insufficient split-prime controls"));Vec(out);
};
