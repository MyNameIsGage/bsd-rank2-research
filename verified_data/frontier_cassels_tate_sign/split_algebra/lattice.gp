phaseRoot(f,r,p,k)={
  my(z=lift(r),fp=deriv(f),m=p);
  for(j=2,k,m*=p;z=lift(Mod(z,m)-subst(f,'x,Mod(z,m))/subst(fp,'x,Mod(z,m))));
  my(v=Mod(z,m));if(subst(f,'x,v)!=0,error("Hensel root"));v
};

basisRows(F,p,k)={
  my(f=Polrev(F[1]),g=Polrev(F[2]),h=Polrev(F[3]),U=polrootsmod(f,p));
  my(u=apply(z->phaseRoot(f,z,p,k),U),a=phaseRoot(g,polrootsmod(g,p)[1],p,k),b=phaseRoot(h,polrootsmod(h,p)[1],p,k));
  my(fr=frame(F,u,a,b),E=ellinit([1,-1,1,-8109,-279017]),C=constants(E,fr[1],fr[2])[1]);
  matrix(25,25,c,j,my(i=(c-1)%5+1,l=(c-1)\5+1);if(i==l,if(j<=5,u[i]^(j-1),0),if(j<=5,0,C[i,l]*u[i]^((j-6)%5)*u[l]^((j-6)\5))))
};

lattice(F)={
  my(p=10529,q=39439,Bq=basisRows(F,q,1),L=List());
  forstep(k=1,4,1,
    my(prec=2^(k-1),m=p^prec,B=basisRows(F,p,prec),V=matrix(20,25,c,j,my(i=(c-1)%4+2,l=(c-1)\4+1);B[i+5*(l-1),j]-i*B[1+5*(l-1),j]));
    my(ix=matindexrank(lift(V)*Mod(1,p))[2],free=setminus([1..25],Set(Vec(ix))));if(#ix!=20,error("local surjectivity"));
    my(D=lift(-vecextract(V,Vec(ix))^-1*vecextract(V,free)),H=matrix(25,25));
    for(i=1,20,H[ix[i],i]=m;for(j=1,5,H[ix[i],20+j]=D[i,j]));
    for(j=1,5,H[free[j],20+j]=1);
    if(V*H!=0*V || abs(matdet(H))!=m^20,error("lattice congruences or index"));
    my(R=H*qflll(H),out=vector(5));
    for(j=1,5,my(v=R[,j],Z=Bq*v,M=matrix(5,5,i,l,Z[i+5*(l-1)]),d=lift(matdet(M)));
      out[j]=[Vec(v),d]);
    listput(L,[prec,20,Vec(ix),out]));
  Vec(L)
};
