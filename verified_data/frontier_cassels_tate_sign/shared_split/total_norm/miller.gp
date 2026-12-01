stepSums(E,B)={
  my(v=vector(4,k,vector(5)),n=#B);
  for(i=1,5,my(S=[0]);for(k=1,4,S=elladd(E,S,B[1+(i+k-2)%5]);v[k][i]=S));
  v
};
edgeFunction(E,B)={
  my(U=matrix(5,5),S=[0]);
  for(i=1,5,my(P=ellneg(E,B[i]));U[i,]=[1,P[1],P[2],P[1]^2,P[1]*P[2]];S=elladd(E,S,B[i]));
  my(v=matker(U));if(matsize(v)!=[5,1]||!v[5,1]||S!=[0],error("incomplete orbit function"));
  Vec(-v[,1]/v[5,1])
};
runMiller(E,V,i,s,U)={
  my(z=1);
  for(k=1,s-1,my(P=ellneg(E,V[k][i]),Q=ellneg(E,V[1][1+(i+k-1)%5]),S=ellneg(E,V[k+1][i]),m=slope(E,P,Q));
    z*=-chordAt(P,m,U)/(U[1]-S[1])
  );z
};
millerChecks(p,theta,star,small,reversed,dcoef)={
  my(E=ellinit([1,-1,1,-8109,-279017],p),rr=Vec(polrootsmod(Polrev(f1),p)),vv=Vec(polrootsmod(Polrev(f2),p)),sq=sqrtint(poldisc(Polrev(f1))/13));
  my(cnt=0,probe=[],stepRows=0);
  for(k=0,23,my(ix=concat(1,Vec(numtoperm(4,k))+vector(4,i,1)),R=vector(5,i,rr[ix[i]]),w=sum(i=1,5,R[i]*R[i%5+1]^2));
    my(d=prod(i=1,4,prod(j=i+1,5,R[i]-R[j]))/sq,bb=polrootsmod('x^2-(d+1)*'x/2+50*d+217,p));
    my(A=stepSums(E,vector(5,i,edgeD(Aco,R[i],R[i%5+1]))),FA=apply(v->edgeFunction(E,v),A));
    foreach(bb,b,my(S=vector(5),a=vv[1]);for(j=1,5,S[j]=a;a=atAB(sig,a,b));
      my(B=stepSums(E,vector(5,i,apply(c->atAB(c,S[i],b),Bco))),FB=apply(v->edgeFunction(E,v),B));
      my(C=atCommon(common,w,b),N=matrix(4,4),T=matrix(4,4),L=1,h=atCommon(theta,w,b),cs=atW(star,h));
      my(delta=2*b-(atW(dcoef,w)+1)/2,wr=atW(reversed,w),aa=w+wr,eta=(w-wr)*delta);
      my(c24=sum(i=0,1,sum(j=0,11,small[2][1+j+12*i]*aa^j*eta^i))/small[1]);
      if(c24*delta^25!=C,error("degree-24 target at split place"));
      for(s=1,4,for(t=1,4,
        T[s,t]=1/prod(j=1,5,atP(FA[s],B[t][j]));
        if(T[s,t]*prod(i=1,5,atP(FB[t],A[s][i]))!=1,error("step reciprocity"));
        N[s,t]=prod(i=1,5,prod(j=1,5,runMiller(E,A,i,s,B[t][j])*runMiller(E,B,j,t,A[1][i])^s));
        if(N[s,t]*C^(s*t)!=T[s,t],error("25-factor norm of normalized consecutive chords"));stepRows++
      ));
      my(ss=[1,3,4,2],ts=[1,2,4,3]);if(prod(j=1,4,T[ss[j],ts[j]])!=cs,error("degree-12 norm comparison"));
      my(prodNorm=prod(j=1,4,N[ss[j],ts[j]])*C^30);
      if(prodNorm!=cs*C,error("explicit correction norm"));
      if(!#probe,probe=[k,lift(b),lift(C),lift(c24),lift(cs),lift(prodNorm),Vec(apply(v->lift(v),Vec(T))),Vec(apply(v->lift(v),Vec(N)))]);
      cnt++
    )
  );[p,cnt,stepRows,probe[1..6],vector(4,i,Vec(probe[7][i])),vector(4,i,Vec(probe[8][i]))]
};
