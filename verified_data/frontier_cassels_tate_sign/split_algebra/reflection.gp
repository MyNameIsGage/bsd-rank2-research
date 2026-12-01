reflected(F,G)={
  my(E=ellinit([1,-1,1,-8109,-279017]),D=sqrtint(poldisc(Polrev(F[1]))/13),out=List());
  forprime(p=137,240631,
    my(R=polrootsmod(Polrev(F[1]),p),aa=polrootsmod(Polrev(F[2]),p));if(#R!=5 || #aa!=5,next);
    my(w=sum(i=1,5,R[i]*R[i%5+1]^2),wr=sum(i=1,5,R[i]*R[(i+3)%5+1]^2),dd=prod(i=1,4,prod(j=i+1,5,R[i]-R[j]))/D);
    my(bb=polrootsmod('z^2-(1+dd)*'z/2+50*dd+217,p));if(#bb!=2,next);
    my(fr=frame(F,R,aa[1],bb[1]),T=fr[1],mT=ellneg(E,T),A=vector(5,i,fr[2][i,i%5+1]),eta=invy(E,T),x=T[1],ze=eta^2);
    my(c=apply(v->subst(Polrev(v[2],'z),'z,w)/v[1],G[2]),cr=apply(v->subst(Polrev(v[2],'z),'z,wr)/v[1],G[2]));
    my(Phi=prod(i=1,5,'z-A[i][1]),Vc=(c[3]+c[5]*'z)/2,Uc=c[1]+c[2]*'z+c[4]*'z^2-Vc*(E.a1*'z+E.a3));
    my(zcurve=4*'z^3+E.b2*'z^2+2*E.b4*'z+E.b6);
    if(Phi!=zcurve*Vc^2-Uc^2,error("orbit polynomial"));
    my(U=subst(Uc,'z,x),V=subst(Vc,'z,x),u=1/evalF(c,T),um=1/evalF(c,mT));
    if(evalF(cr,T)!=-1/um || evalF(cr,mT)!=-1/u,error("reflected function"));
    my(up=u*eta^5,down=-um*eta^5,xi=U*eta,t=xi^2,kp=vector(5,i,ze/(x-A[i][1])));
    if(prod(i=1,5,kp[i])!=up*down,error("twice-fixed product"));
    my(z=vector(5,i,if(i==1,xi*(up+down)/(up-down),0)),coef=Vec(prod(i=1,5,'z+z[i]))[2..6]);
    if(coef[5]+coef[3]*t+coef[1]*t^2+ze*V*(coef[4]+coef[2]*t+t^2)!=0,error("two-involution scalar equation"));
    my(lam=vector(5,i,(kp[i]*(z[i]+xi)/(z[i]-xi))^3/(up*eta)));
    if(prod(i=1,5,lam[i])!=u,error("original signed norm recovery"));
    listput(out,[p,lift(u),lift(1/evalF(cr,T)),lift(ze*V),lift(t),lift(z[1]),lift(prod(i=1,5,lam[i]))]));
  Vec(out)
};

reverseSieve(F,G)={
  my(primes=G[2],cc=G[1],E=ellinit([1,-1,1,-8109,-279017]),W=vector(90,i,[]),visits=0,places=List());
  foreach(primes,p,
    my(R=polrootsmod(Polrev(F[2]),p),S=polrootsmod(Polrev(F[1]),p),bb=polrootsmod(Polrev(F[3]),p));
    for(bi=1,#bb,my(b=bb[bi],a=R[1],roots=vector(5),As=vector(5));
      for(i=1,5,roots[i]=a;As[i]=apply(v->decode(v,a,b),F[5]);a=decode(F[6],a,b));
      if(a!=R[1] || #Set(roots)!=5,error("row-5 cycle"));
      my(co=apply(v->subst(Polrev(v[2],'z),'z,b)/v[1],cc));
      for(ij=1,25,my(I=(ij-1)%5+1,J=(ij-1)\5+1);if(I==J,next);
        my(T=apply(v->decode(v,S[I],S[J]),F[4]),x=T[1],eta=invy(E,T),ze=eta^2);
        my(V=-(co[3]+co[5]*x)/2,U=co[1]+co[2]*x+co[4]*x^2+V*(E.a1*x+E.a3),av=ze*V,xi=eta*U);
        if(!av || !xi,next);
        my(ep=xi/av,dp=vector(5,i,x-As[i][1]),prodD=prod(i=1,5,dp[i]));
        if(!prodD,next);
        if((U+V*eta)!=evalF(co,ellneg(E,T)) || U^2-V^2*ze!=-prodD,error("reversed quintic mark"));
        visits++;listput(places,[p,lift(b),lift(S[I]),lift(S[J])]);
        my(C=vector(5,i,my(j=i%5+1,rs=roots[i]+roots[j],rp=roots[i]*roots[j],X=As[i][1],d=dp[i]);[0,1,-1,rs,rp,X,X/d,d,1/d]));
        my(D=vector(5,i,my(j=i%5+1,rs=roots[i]+roots[j],rp=roots[i]*roots[j],X=As[i][1],d=dp[i],Y=(roots[j]-roots[i])*invy(E,As[i]));[1,rs,rp,X,d,1/d,rs^2,rp^2,Y,Y/d]));
        for(k=1,90,if(!#W[k],
          my(c=(k-1)\10+1,d=(k-1)%10+1,ss=vector(5,i,C[i][c]+'z*D[i][d]),h=(ep+1)*prod(i=1,5,ss[i]+ep)+(ep-1)*prod(i=1,5,ss[i]-ep));
          if(poldegree(h)!=5,next);
          h/=pollead(h);if(#polrootsmod(h,p)==0,my(hv=lift(Vec(h)),g=gcd(h,lift(Mod('z,h)^p-Mod('z,h))));if(poldegree(g)!=0,error("root test"));W[k]=[p,lift(b),lift(S[I]),lift(S[J]),hv])));
        if(sum(k=1,90,#W[k]>0)==90,break(3)))));
  [Vec(places),W]
};
