\\ Arithmetic of a Pfaffian genus-one quintic. Vectors of point coordinates are columns.
pfValue(R,v)={
  my(a=R*v);
  [a[5]*a[10]-a[6]*a[9]+a[7]*a[8],
   a[2]*a[10]-a[3]*a[9]+a[4]*a[8],
   a[1]*a[10]-a[3]*a[7]+a[4]*a[6],
   a[1]*a[9]-a[2]*a[7]+a[4]*a[5],
   a[1]*a[8]-a[2]*a[6]+a[3]*a[5]];
};
forms(row)={
  my(R=matrix(10,5,i,j,row[5*i-5+j]),e=matid(5));
  my(q=vector(5,i,matrix(5,5)),diag=vector(5,i,pfValue(R,e[,i])));
  for(i=1,5,for(j=i,5,my(v=if(i==j,diag[i],(pfValue(R,e[,i]+e[,j])-diag[i]-diag[j])/2));
    for(k=1,5,q[k][i,j]=q[k][j,i]=v[k])));
  q;
};
\\ Multiplication from degrees 2 to 3 on a hyperplane section in P^3.
section(Q,h)={
  my(A=matker(Mat(h)),quad=apply(B->A~*B*A,Q),m2=List(),m3=List());
  for(i=1,4,for(j=i,4,listput(m2,[i,j]);for(k=j,4,listput(m3,[i,j,k]))));
  m2=Vec(m2);m3=Vec(m3);
  my(G=matrix(10,5,u,v,my(i=m2[u][1],j=m2[u][2]);quad[v][i,j]*if(i==j,1,2)));
  my(C=vector(4,i,matrix(20,10)),relations=matrix(20,20));
  for(i=1,4,for(j=1,10,C[i][setsearch(m3,vecsort(concat(i,m2[j]))),j]=1);
    for(j=1,5,relations[,5*i-5+j]=(C[i]*G)[,j]));
  my(U=matker(G~)~,V=matker(relations~)~);
  if(matsize(U)[1]!=5 || matsize(V)[1]!=5,error("nonfinite hyperplane section"));
  my(piv=matindexrank(U)[2],M=vector(4,i,V*vecextract(C[i],(1<<20)-1,piv)));
  for(i=1,4,if(matdet(M[i]),my(J=M[i]^-1);return([A,i,apply(B->J*B,M)])));
  error("no affine coordinate covers hyperplane section");
};
isOn(Q,P)=sum(i=1,5,(P~*Q[i]*P)!=0)==0;
firstPoint(Q,p)={
  for(n=1,45,my(h=vector(5,i,Mod(random(p),p)),A,sec);
    if(h==vector(5),next);
    iferr(sec=section(Q,h),err,next);A=sec[1];
    my(M=sec[3],G=sum(i=1,4,random(p)*M[i]),ff=charpoly(G));
    if(poldegree(gcd(ff,deriv(ff)))>0,next);
    foreach(polrootsmod(ff,p),a,
      my(ker=matker(G-a*matid(5)),v=ker[,1],slot=1);
      while(v[slot]==0,slot++);
      my(P=A*vector(4,i,(M[i]*v)[slot]/v[slot])~);
      if(!isOn(Q,P),error("section point off curve"));
      return(P)));
  error("no points in bounded section search");
};
\\ Taylor vectors in one rational chart at a nonsingular point.
jets(Q,P,N)={
  my(slot=1);while(P[slot]==0,slot++);
  my(J=vector(N+1,i,vector(5)~));J[1]=P/P[slot];
  my(D=matrix(5,5,i,j,2*(Q[i]*J[1])[j]),cols=select(i->i!=slot,[1..5]));
  my(I=matindexrank(vecextract(D,31,cols)),eqs=Vec(I[1]),deps=vector(#I[2],i,cols[I[2][i]]));
  if(#eqs!=3,error("singular chart"));
  my(free=select(i->!setsearch(Set(deps),i),cols)[1],A=vecextract(D,eqs,deps)^-1);
  J[2][free]=1;
  for(k=1,N,
    my(z=vector(5,i,D[i,]*J[k+1]+sum(j=1,k-1,J[j+1]~*Q[i]*J[k-j+1]))~);
    my(c=-A*vecextract(z,eqs));
    for(i=1,3,J[k+1][deps[i]]=c[i]);
    if(D*J[k+1]+vector(5,i,sum(j=1,k-1,J[j+1]~*Q[i]*J[k-j+1]))~!=vector(5)~,error("jet error")));
  J;
};
hyper(Q,P,J)={
  my(h=matker(Mat(J[1..4])~)[,1]~);
  if(h*J[5]==0,return([h,P]));
  my(sec=section(Q,h),A=sec[1],a=sec[2],M=sec[3],coords=matinverseimage(A,P));
  my(S=A*vector(4,i,trace(M[i])-4*coords[i]/coords[a])~);
  if(!isOn(Q,S) || h*S,error("residual point is invalid"));
  [h,S];
};
findForm(rows,nonzero)={
  my(K=matker(Mat(rows)~));for(i=1,matsize(K)[2],if(K[,i]~*nonzero,return(K[,i]~)));
  error("expected section missing");
};
valueSeries(L,j)=sum(i=1,#j,L*j[i]*'x^(i-1))+O('x^#j);
pointedChart(Q,P)={
  my(J=jets(Q,P,12),hs=hyper(Q,P,J),h=hs[1],S=hs[2]);
  if(h*J[5]==0,return([]));
  my(f=findForm([S,J[1],J[2]],J[3]),g=findForm([S,J[1]],J[2]));
  f=f*(h*J[5])/(f*J[3]);g=g*(h*J[5])/(g*J[2]);
  my(den=valueSeries(h,J),xx=valueSeries(f,J)/den,yy=valueSeries(g,J)/den);
  my(diff=yy^2-xx^3,func=[xx*yy,xx^2,yy,xx,1],poles=[5,4,3,2,0],co=vector(5));
  for(i=1,5,co[i]=polcoef(diff,-poles[i]);diff-=co[i]*func[i]);
  if(valuation(diff,'x)<1,error("Weierstrass relation"));
  my(a=[-co[1],co[2],-co[3],co[4],co[5]],K=jets(Q,S,1));
  my(U=[(f*K[2])/(h*K[2]),(g*K[2])/(h*K[2])]);
  return([a,U,J[1],J[2],h,f,g]);
};
weightOnQuintic(Q,p,card)={
  my(P=firstPoint(Q,p),chart=pointedChart(Q,P));
  if(!#chart,return([0,1]));
  my(E=ellinit(chart[1],p),U=chart[2],T=ellmul(E,U,card/5));
  if(ellcard(E)!=card,error("wrong Jacobian point count"));
  if(!ellisoncurve(E,U),error("residual point off Weierstrass model"));
  if(T==[0],return([0,0]));
  my(root=znprimroot(p)^((p-1)/5),w=znlog(elltatepairing(E,T,U,5)^((p-1)/5),root,5));
  if(!w,error("degenerate local weight"));
  [w,0];
};
