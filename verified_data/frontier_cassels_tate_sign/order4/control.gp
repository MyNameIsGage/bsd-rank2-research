checkAt(p)={
  my(rr=Vec(polrootsmod(Polrev(first),p)),aa=Vec(polrootsmod(Polrev(second),p)),E=ellinit([1,-1,1,-8109,-279017],p));
  my(autos=nfgaloisconj(Polrev(quartic,'y)),out=List(),places=List(),fifth=0,checks=0,K=List(),Y=0);
  for(x0=1,150,Y=ellordinate(E,x0);if(#Y,listput(K,[Mod(x0,p),Y[1]]);if(#K>=10,break)));
  my(IX=[1,3,4,2],sq=sqrtint(poldisc(Polrev(first))/13));
  for(k=0,23,my(idx=concat(1,Vec(numtoperm(4,k))+vector(4,i,1)),R=vector(5,i,rr[idx[i]]));
    my(d=prod(i=1,4,prod(j=i+1,5,R[i]-R[j]))/sq,bb=polrootsmod('x^2-(d+1)*'x/2+50*d+217,p));
    foreach(bb,b,foreach(aa,a,
      my(h=0,cs=1,bb0=b,ss=atAB(sigmaA,a,b),ss2=atAB(sigmaA,ss,b),bb1=0);
      foreach(autos,z,if(atAB(sigmaA,a,subst(z,'y,b))==ss2,bb1=z));
      if(!bb1,error("quartic action at prime"));
      for(j=1,4,my(step=IX[j],w=sum(i=0,4,R[1+i]*R[1+(i+step)%5]^2),T=apply(row->atAB(row,a,bb0),Tco));
        my(cj=atWBA(scalar,w,bb0,a),cd=0);
        if(k==0,my(A=vector(5,i,my(u=R[1+((i-1)*step)%5],v=R[1+(i*step)%5]);vector(2,n,sum(l=0,4,sum(m=0,3,Aco[n][2][1+l+5*m]*u^l*v^m))/Aco[n][1])));
          foreach(K,Z,my(z=chordProduct(E,A,T,Z));if(#z,if(z[1]!=cj,error("chord discrepancy"));cd++;checks++;if(cd==2,break)));if(cd<2,error("few checks")));
        cs*=cj;h+=w*bb0;bb0=subst(bb1,'y,bb0));
      if(subst(Polrev(field12),x,h),error("intermediate field"));
      my(v=sum(i=1,5,a^(i-1)*atW(target[i],h)));if(v!=cs,error("quartic transfer target"));
      listput(places,[lift(h),lift(a),lift(cs)]);
      if(cs^((p-1)/5)!=1,fifth++);if(!#out,listput(out,[lift(h),lift(a),lift(cs),lift(cs^((p-1)/5))])))));
  my(vec=Vec(places));if(#Set(vec)!=60 || #vec!=240,error("fixed place count"));
  [p,#vec,#Set(vec),checks,fifth,Vec(out)[1]];
};
