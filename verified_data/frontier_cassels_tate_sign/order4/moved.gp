moveCheck(E,A,B,p)={
  my(F=fromEdges(E,A),G=fromEdges(E,B),out=List(),skip=Set(concat(concat(A,B),concat(vector(5,i,vector(5,j,elladd(E,A[i],B[j])))))));
  my(U=(P,k,h)->(k-P[2])/(P[1]-h),ev=(q,P)->atPoint(q,ellneg(E,P)));
  for(k=0,100,my(R=polrootsmod('x^3+E.a2*'x^2+E.a4*'x+E.a6-k^2-E.a1*k*'x-E.a3*k,p));
    if(#R!=3,next);my(plus=vector(3,i,[R[i],Mod(k,p)]));
    if(#setintersect(Set(plus),skip),next);
    for(h=0,100,my(Y=ellordinate(E,Mod(h,p)));if(#Y!=2,next);
      my(minus=vector(2,i,[Mod(h,p),Y[i]]),pts=concat(plus,minus));
      if(#Set(pts)!=5 || #setintersect(Set(minus),skip),next);
      my(generic=1);foreach(pts,P,if(!ev(F,P) || !ev(G,P),generic=0));
      if(!generic,next);
      my(W=matrix(5,5,i,j,U(elladd(E,A[i],B[j]),k,h)/(U(A[i],k,h)*U(B[j],k,h))));
      my(sample=0);
      for(j=1,5,my(left=1,right=1);
        for(l=1,5,my(P=pts[l],v=ev(F,ellsub(E,P,B[j]))/ev(F,P),t=ev(G,ellsub(E,P,A[j]))/ev(G,P));if(l<=3,left*=v;right*=t,left/=v;right/=t));
        if(left!=atPoint(F,B[j])*prod(i=1,5,W[i,j]) || right!=atPoint(G,A[j])*prod(i=1,5,W[j,i]),error("moving divisor factors"));
        if(j==1,sample=lift([left,right,W[1,1]])));
      listput(out,[k,h,sample]);break);
    if(#out>=2,break));
  if(#out!=2,error("few admissible moves"));[p,Vec(out)];
};
testMoved(id,p)={
  my(E=ellinit(model,p),R=polrootsmod(Polrev(fx),p),S=polrootsmod(Polrev(fy),p));
  my(A=vector(5,i,edgePair(ax,R[i],R[i%5+1])),B=vector(5));
  if(id==2834,my(d=prod(i=1,4,prod(j=i+1,5,R[i]-R[j]))/sqrtint(poldisc(Polrev(fx))/13));
    my(b=polrootsmod('x^2-(d+1)*'x/2+50*d+217,p)[1],a=S[1]);
    for(j=1,5,B[j]=apply(v->atAB(v,a,b),by);a=atAB(act,a,b)),
    B=vector(5,i,edgePair(by,S[i],S[i%5+1])));
  if(mode==1,return(moveCheck(E,A,B,p)));
  my(bs=[1,3,4,2],seq=[1,2,4,3],S0=1,S1=1,Nn=1);
  for(j=1,4,my(s=bs[j],t=seq[j]);
    my(U=vector(5,i,edgePair(ax,R[i],R[1+(i+s-1)%5])),
       V=vector(5,i,my(Q=[0]);for(k=0,t-1,Q=elladd(E,Q,B[1+(i+k-1)%5]));Q),
       F=fromEdges(E,U),G=fromEdges(E,apply(P->ellneg(E,P),U)));
    S0/=prod(i=1,5,atPoint(F,V[i]));S1/=prod(i=1,5,atPoint(G,V[i]));
    Nn/=prod(i=1,5,prod(k=1,5,V[k][1]-U[i][1])));
  if(S0*S1!=Nn || S0==S1,error("norm down"));
  my(q=S0-S1,z=S0+S1,Nv=q^24*(z+q),barNv=(-q)^24*(z-q));
  if(Nv/S0!=barNv/S1 || (Nn*Nv/barNv)^13/S0^25!=S0,error("phase recovery"));
  [p,lift(S0),lift(S1),lift(Nn),lift(Nv),lift(barNv)];
};
