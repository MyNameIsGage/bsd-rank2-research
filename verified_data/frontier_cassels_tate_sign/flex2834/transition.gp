read("geometry.gp");read("jets.gp");read("payload.gp");
at(s,a)=subst(lift(s),'z,a);
control(C0,f,p,start)={
  for(a=start,start+100,
    my(r=Mod(a,p),ds=polrootsmod(subst(C0,'z,r),p));
    if(subst(f,'z,r)==0,next);
    foreach(ds,d,my(pair=plane(r,'x,d),g=gcd(pair[1],pair[2]));
      if(poldegree(g)!=1,next);
      my(c=-polcoef(g,0,'x)/polcoef(g,1,'x));
      if(plane(r,c,d)==[0,0],return([1,r,bFrom(r,c,d),c,d]))
    )
  );
  error("no regular control")
};
section(Js,idx)={
  my(v=vecsort(idx),A=matrix(5,5),r=0);
  for(i=1,5,if(i==1||v[i]!=v[i-1],r=1,r++);A[i,]=Js[v[i]][r,]);
  my(K=matker(A));
  if(matsize(K)!=[5,1],error("hyperplane incidence has wrong kernel"));
  my(L=K[,1]);L/L[vecmax(select(k->L[k]!=0,[1,2,3,4,5]))]
};
run()={
  my(p=246641,v=payload(),f=v[1],zs=polrootsmod(f,p),data=readstr("identify.txt"),F=ellinit([1,0,0,-607,5721],p));
  my(sx=polyAfter(data[2],"x_F(S) = "),sy=polyAfter(data[3],"y_F(S) = "));
  my(D=apply(z0->apply(V->at(V,z0),v[2]),zs),H=apply(z0->apply(V->at(V,z0),v[3])~,zs),Js=apply(B->jetAt(B[2],B[4],B[5],5),D));
  my(S=apply(t->[at(sx,t),at(sy,t)],zs),indices=Map());for(i=1,25,mapput(indices,S[i],i));
  my(Ts=concat(apply(xx->apply(yy->[xx,yy],ellordinate(F,xx)),polrootsmod(elldivpol(F,5),p))));
  my(W=control(eliminant('z),f,p,0),R=control(eliminant('z),f,p,2),E1=apply(h->W*h,H),E2=apply(h->R*h,H),nclasses=0);
  if(#Set(Ts)!=24||W==R,error("bad controls"));
  print("prime ",p," controls W=",lift(W)," R=",lift(R));
  print("rows [T_F,nonidentity b of 625,nonidentity c of 15625,b_(1,2),c_(1,2,3)]");
  for(t=1,24,
    my(T=Ts[t],P=apply(B->mapget(indices,elladd(F,B,T)),S),fW=vector(25,i,E1[P[i]]/E1[i]),fR=vector(25,i,E2[P[i]]/E2[i]));
    if(vecprod(fW)!=1||vecprod(fR)!=1,error("naive norm"));
    my(G=matrix(25,25),G2=matrix(25,25),B=matrix(25,25),Q=matrix(25,25),nn=0,cc=0,samp=0);
    for(i=1,25,for(j=1,25,
      my(n=mapget(indices,ellsub(F,ellsub(F,ellmul(F,S[i],2),S[j]),T)));
      my(up=section(Js,[i,i,i,P[j],n]),dn=section(Js,[i,i,j,P[i],n]));
      G[i,j]=(W*up)/(W*dn);G2[i,j]=(R*up)/(R*dn);
      B[i,j]=fW[j]/(fW[i]*G[i,j]^5);
      if(B[i,j]!=fR[j]/(fR[i]*G2[i,j]^5),error("twisted fifth-power scalar"));
      if(B[i,j]!=1,nn++)
    ));
    for(i=1,25,for(j=1,25,for(k=1,25,
      my(c=G[i,j]*G[j,k]/G[i,k]);
      if(c!=G2[i,j]*G2[j,k]/G2[i,k],error("transition scalar"));
      if(B[i,k]!=B[i,j]*B[j,k]*c^5,error("two cochains"));
      if(c!=1,cc++);if(i==1,Q[j,k]=c);if([i,j,k]==[1,2,3],samp=c)
    )));
    for(j=1,25,for(k=1,25,for(l=1,25,
      if(Q[j,k]*Q[k,l]!=Q[j,l]*G[j,k]*G[k,l]/G[j,l],error("scalar 2-cocycle"))
    )));
    print([lift(T),nn,cc,lift(B[1,2]),lift(samp)]);nclasses++
  );
  if(nclasses!=24,error("coverage"));
  print("15000 transition ratios and fifth-power scalars, 375000 triples, 375000 based quadruples: all checked");
  print("PASS")
};
run();
quit;
