atW(r,w)=subst(Polrev(r[2],'x),'x,w)/r[1];
atAB(r,a,b)=sum(i=0,4,sum(j=0,3,r[2][1+i+5*j]*a^i*b^j))/r[1];
edgeD(co,r,s)=vector(2,k,sum(i=0,4,sum(j=0,3,co[k][2][1+i+5*j]*r^i*s^j))/co[k][1]);
atP(F,P)=F*[1,P[1],P[2],P[1]^2,P[1]*P[2]]~;
findPrimes(n)={
  my(out=List());
  forprime(p=100001,5000000,
    if(p%5!=1,next);
    if(#polrootsmod(Polrev(f1),p)!=5||#polrootsmod(Polrev(f2),p)!=5,next);
    listput(out,p);if(#out==n,break)
  );if(#out<n,error("split primes"));Vec(out)
};
slope(E,P,Q)=if(P==Q,(3*P[1]^2+2*E.a2*P[1]+E.a4-E.a1*P[2])/(2*P[2]+E.a1*P[1]+E.a3),(Q[2]-P[2])/(Q[1]-P[1]));
y2(E,P)=2*P[2]+E.a1*P[1]+E.a3;
tangNumerator(E,P)=3*P[1]^2+2*E.a2*P[1]+E.a4-E.a1*P[2];
chordAt(P,m,Z)=Z[2]-P[2]-m*(Z[1]-P[1]);
orderedFactors(E,P,Q,Pn,Qn,r,s)={
  my(D=elladd(E,P,Q),m=slope(E,P,Q),mP=slope(E,P,Pn),mQ=slope(E,Q,Qn),D2=elladd(E,Pn,Qn));
  if(D==[0]||D2==[0],error("special exceptional edge"));
  my(CP=elladd(E,P,Pn),CQ=elladd(E,Q,Qn));if(CP==[0]||CQ==[0],error("consecutive negatives"));
  [P[1]+Q[1],P[1]-Q[1],P[2]+Q[2],P[2]-Q[2],y2(E,P)+y2(E,Q),y2(E,P)-y2(E,Q),
   P[1]*Q[2]-P[2]*Q[1],m,P[2]-m*P[1],D[1],D[2],y2(E,D),tangNumerator(E,D),
   (slope(E,P,P)-m),(slope(E,Q,Q)-m),chordAt(P,m,Pn),chordAt(P,m,Qn),chordAt(P,m,D2),
   chordAt(P,mP,Q),chordAt(Q,mQ,P),(Q[1]-CP[1]),(P[1]-CQ[1]),
   chordAt(P,slope(E,P,P),Q),chordAt(Q,slope(E,Q,Q),P),
   D[1]-r,D[1]-s,y2(E,D)-r,y2(E,D)-s,D[1]-D2[1],y2(E,D)-y2(E,D2)]
};
table(p)={
  my(E=ellinit([1,-1,1,-8109,-279017],p),rr=Vec(polrootsmod(Polrev(f1),p)),vv=Vec(polrootsmod(Polrev(f2),p)),sq=sqrtint(poldisc(Polrev(f1))/13),rows=List());
  my(z=znprimroot(p)^((p-1)/5));
  if(#rr!=5||#vv!=5,error("nonsplit prime"));
  for(k=0,23,my(idx=concat(1,Vec(numtoperm(4,k))+vector(4,i,1)),R=vector(5,i,rr[idx[i]]),w=sum(i=1,5,R[i]*R[i%5+1]^2));
    my(d=prod(i=1,4,prod(j=i+1,5,R[i]-R[j]))/sq,bb=polrootsmod('x^2-(d+1)*'x/2+50*d+217,p));
    my(FX=apply(c->atW(c,w),Xfun),A=vector(2,st,vector(5,i,edgeD(Aco,R[i],R[1+(i-1+st)%5]))));
    foreach(bb,b,
      my(FY0=apply(c->atW(c,b),Yfun),S=vector(5),a=vv[1]);for(j=1,5,S[j]=a;a=atAB(sig,a,b));if(a!=S[1]||#Set(S)!=5,error("wrong second orbit"));
      my(B1=vector(5,j,apply(c->atAB(c,S[j],b),Bco)),B=[B1,vector(5,i,elladd(E,B1[i],B1[i%5+1]))]);
      my(C=sum(i=0,1,sum(j=0,23,common[2][1+j+24*i]*w^j*b^i))/common[1]);
      if(C*prod(i=1,5,atP(FX,B1[i]))!=1||C*prod(i=1,5,atP(FY0,A[1][i]))!=1,error("common scalar"));
      positive(E,FX,A[1],B1,C);
      my(norms=List());
      for(sa=1,2,for(sb=1,2,forstep(sgn=-1,1,2,
        my(N=vector(30,i,Mod(1,p)));
        for(i=1,5,for(j=1,5,
          my(P=A[sa][i],Q=B[sb][j],Pn=A[sa][1+(i-1+sa)%5],Qn=B[sb][1+(j-1+sb)%5]);if(sgn<0,Q=ellneg(E,Q);Qn=ellneg(E,Qn));
          my(n=orderedFactors(E,P,Q,Pn,Qn,R[i],S[j]));for(t=1,#N,N[t]*=n[t])
        ));
        foreach(N,v,listput(norms,v))
      )));
      my(v=concat(Vec(norms),[C]),cs=apply(t->if(t==0,-1,znlog(t^((p-1)/5),z,5)),v));
      listput(rows,[k,lift(d),lift(w),lift(b),lift(S[1]),lift(C),cs])
    )
  );if(#rows!=48,error("embedding count"));Vec(rows)
};
