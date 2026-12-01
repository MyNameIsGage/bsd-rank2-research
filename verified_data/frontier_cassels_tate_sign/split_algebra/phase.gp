invy(E,P)=2*P[2]+E.a1*P[1]+E.a3;
evalF(co,T)=co*[1,T[1],T[2],T[1]^2,T[1]*T[2]]~;

normExact(F,G)={
  my(w=Mod('z,Polrev(G[1],'z)),atw=v->subst(Polrev(v[2],'z),'z,w)/v[1],co=apply(atw,G[2]),dd=atw(G[3]));
  my(b=Mod('y,'y^2-(1+dd)*'y/2+50*dd+217),a=Mod('x,Polrev(F[2],'x)*b^0));
  my(E=ellinit([1,-1,1,-8109,-279017]),T=apply(v->decode(v,a,b),F[5]),mT=ellneg(E,T),eta=invy(E,T));
  my(u=sum(i=0,4,sum(j=0,1,sum(k=0,23,G[4][2][1+k+24*j+48*i]*w^k*b^j*a^i)))/G[4][1],um=1/evalF(co,mT));
  if(u*evalF(co,T)!=1 || !eta || u==um || u==-um,error("archived scalar or degenerate phase"));
  my(h0=co[1]+co[2]*T[1]+co[4]*T[1]^2,h1=co[3]+co[5]*T[1],rhs=T[1]^3+E.a2*T[1]^2+E.a4*T[1]+E.a6);
  my(v=h0^2-(E.a1*T[1]+E.a3)*h0*h1-rhs*h1^2);
  if(u*um*v!=1 || eta^2!=4*T[1]^3+E.b2*T[1]^2+2*E.b4*T[1]+E.b6,error("quadratic norm"));
  [u*evalF(co,T)==1,u!=um,u!=-um,u*um*v==1]
};

normLocal(F,G)={
  my(E=ellinit([1,-1,1,-8109,-279017]),seen=List(),alive=vector(24,i,1),baseWitness=[]);
  my(D=sqrtint(poldisc(Polrev(F[1]))/13));
  forprime(p=137,400000,
    my(R=polrootsmod(Polrev(F[1]),p),aa=polrootsmod(Polrev(F[2]),p));if(#R!=5 || #aa!=5,next);
    my(dd=prod(i=1,4,prod(j=i+1,5,R[i]-R[j]))/D,bb=polrootsmod('x^2-(1+dd)*'x/2+50*dd+217,p));if(#bb!=2,next);
    if(!prod(i=1,5,G[2][i][1]*Mod(1,p)),next);
    my(a=aa[1],b=bb[1],fr=frame(F,R,a,b),T=fr[1],A=vector(5,i,fr[2][i,i%5+1]),neg=ellneg(E,T),eta=invy(E,T),x=T[1],w=sum(i=1,5,R[i]*R[i%5+1]^2));
    my(coeff=apply(v->subst(Polrev(v[2],'z),'z,w)/v[1],G[2]),u=1/evalF(coeff,T),um=1/evalF(coeff,neg));
    my(xs=apply(P->P[1],A),ys=apply(P->invy(E,P),A),kk=apply(z->1/(z-x),xs),s=decode(F[6],a,b));
    if(prod(i=1,5,kk[i])!=u*um,error("norm reciprocal sign"));
    if(!eta || u==um || u==-um,next);
    my(z=vector(5,i,if(i==1,eta*(u+um)/(u-um),0)),up=prod(i=1,5,z[i]+eta),down=prod(i=1,5,z[i]-eta));
    my(el=Vec(prod(i=1,5,'z+z[i]))[2..6],t=eta^2,u0=(u+um)/2,u1=(u-um)/(2*eta));
    if(up*um!=down*u || u0*(t^2+el[2]*t+el[4])!=u1*(el[1]*t^2+el[3]*t+el[5]),error("phase equation"));
    my(lam=vector(5,i,(kk[i]*(z[i]+eta)/(z[i]-eta))^3/u));
    if(prod(i=1,5,lam[i])!=u,error("failed global recovery identity at split place"));
    my(we=matrix(12,5,j,i,my(xx=xs[i],yy=ys[i],d=x-xx,iN=i%5+1,iP=(i+3)%5+1,slN=(ys[iN]-yy)/(xs[iN]-xx),slP=(ys[iP]-yy)/(xs[iP]-xx),slT=(12*xx^2+2*E.b2*xx+2*E.b4)/(2*yy));
      [xx,yy,yy+d,yy-d,yy+d*slN,yy+d*slP,yy+d*slT,yy*d,yy/d,(a+s)*yy,(a*s)*yy,(a+s)*d+yy][j]));
    for(k=1,24,if(alive[k],my(j=(k+1)\2,sg=if(k%2,1,-1),l=prod(i=1,5,we[j,i]*sg+eta),r=prod(i=1,5,we[j,i]*sg-eta));
      if(l*um!=r*u,alive[k]=0)));
    if(p%5==1 && (u/um)^((p-1)/5)!=1 && !#baseWitness,baseWitness=[p,lift(u/um),lift((u/um)^((p-1)/5))]);
    listput(seen,[p,lift(u),lift(um),lift(prod(i=1,5,kk[i])),lift(z[1]),lift(lam),vecsum(alive)]);
    if(#seen>=3 && !vecsum(alive) && #baseWitness,break));
  [Vec(seen),select(i->alive[i],[1..24]),baseWitness]
};
