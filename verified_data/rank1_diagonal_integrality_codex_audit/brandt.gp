\\ B = (-3,-389). Coordinates in R = Z[w] + Z[w]D, w=(-1+i)/2, D=i(1+j)/3.
check(c,s)=if(!c,error(s));
\\ The optional secondary case uses B=(-7,-433), D=i(1+j)/7.
aux=(type(levelN)=="t_INT" && levelN==433);
disc=if(aux,433,389); basisD=if(aux,7,3);
U=matid(4); B=[1,-1/2,0,-1/2;0,1/2,1/basisD,-1/(2*basisD);0,0,0,-1/2;0,0,1/basisD,-1/(2*basisD)];
G=2*B~*matdiagonal([1,basisD,disc,basisD*disc])*B; bar=B^-1*matdiagonal([1,-1,-1,-1])*B;
left(v)={
  my([a,b,c,d]=Vec(B*v));
  B^-1*[a,-basisD*b,-disc*c,-basisD*disc*d;b,a,-disc*d,disc*c;c,basisD*d,a,-basisD*b;d,-c,b,a]*B
};
L=vector(4,i,left(U[,i]));
mul(v)=sum(i=1,4,v[i]*L[i]);
normB(v)=v~*G*v/2;
inn(J)=sqrtint(abs(matdet(J)));
prodlat(A,C)=mathnf(concat(vector(4,j,mul(A[,j])*C)));
form(J)={
  my(g=J~*G*J/inn(J));
  check(denominator(g)==1 && matdet(g)==disc^2,"norm lattice"); g
};
autcount(A,C)=qfminim(form(prodlat(A,bar*C)),2,0)[1]/2;
\\ A cheap isometry invariant only filters candidates. Certify by a norm-one element of A C^-1.
classes=List(); signatures=List();
which(J,add=0)={
  my(g=form(J),h=qflllgram(g,1),sig=qfrep(h~*g*h,12,1));
  J=J*h;
  for(i=1,#classes,if(signatures[i]==sig && autcount(J,classes[i]),return(i)));
  check(add,"unclassified ideal"); listput(classes,J);listput(signatures,sig);#classes
};
\\ For a primitive singular t mod p, tR is one rank-one right ideal.
\\ A left multiple s with independent image gives the entire pencil (t+c*s)R, sR.
pencil(p)={
  my(t,s);
  for(k=1,p^4-1,
    t=vector(4,b,(k\p^(b-1))%p)~;
    if(normB(t)%p,next);
    for(j=1,4,s=L[j]*t;
      if(matrank(Mod(concat(mul(s),mul(t)),p))==4,return(concat(vector(p,i,t+(i-1)*s),[s])))));
  error("no pencil")
};
generator(J,p)={
  my(x,n=inn(J));
  for(k=1,p^4-1,x=J*vector(4,b,(k\p^(b-1))%p)~; if((normB(x)/n)%p,return(x)));
  error("local generator")
};
edges(J,p,V,add)={
  my(A=mul(generator(J,p)));
  vector(p+1,i,which(mathnf(concat(p*J,A*mul(V[i]))),add))
};
brandt()={
  my(V=pencil(2),i=1,H=List(),t,w,fish,ker,phi,ell=ellinit(if(aux,[1,0,0,0,1],[0,1,1,-2,0])));
  check(matdet(G)==disc^2 && denominator(concat(L))==1,"order");
  for(j=1,4,check(L[j]~*G*L[j]==G*normB(U[,j]),"composition"));
  which(U,1);
  while(i<=#classes,listput(H,edges(classes[i],2,V,1));i++);
  w=vector(#classes,j,autcount(classes[j],classes[j]));
  print("weights ",w);
  check(#w==if(aux,36,33) && sum(j=1,#w,1/w[j])==(disc-1)/12,"mass");
  forprime(p=2,13,
    if(p>2,V=pencil(p);H=vector(#w,j,edges(classes[j],p,V,0)));
    t=matrix(#w,#w,j,k,sum(b=1,p+1,H[j][b]==k));
    check(t*matdiagonal(w)==matdiagonal(w)*t~,"adjoint");
    fish=if(p==2,t-ellap(ell,p),matconcat([fish;t-ellap(ell,p)]));
    ker=matkerint(fish);
    print("hecke ",[p,ellap(ell,p),matsize(ker)[2],Vec(t[1,])]));
  check(matsize(ker)[2]==1,"eigenline"); phi=ker[,1];
  check(sum(j=1,#w,phi[j]/w[j])==0 && sum(j=1,#w,phi[j]^2/w[j])==if(aux,28,40),"norm");
  print("phi ",Vec(phi)); phi
};
F=brandt();

\\ Global CM-stable ideals. For D=-139 use a=(31,172+xi) where xi^2-xi+35=0.
\\ (172+xi) has norm 29791; a^3=(172+xi). Use the same local R for every ideal.
orbit(d)={
  if(d==7 && aux,print("orbit ",[7,[1],[F[which(U)]]]);return([[U,U],left(B^-1*[0,1,0,0]~),1]));
  my(delta=if(d==139,[0,58,0,1]~/9,[0,51,1,0]~/64),Z=left(B^-1*delta),X=if(d==139,(U+Z)/2,Z));
  my(h=if(d==139,3,1),J=vector(h+1),M=if(h==3,172*U+X,U),r=denominator(X));
  check(Z^2==-d*U,"CM embedding");
  J[1]=mathnf(concat(r*U,r*X));
  for(i=1,h,J[i+1]=if(h==3,mathnf(concat(31*J[i],M*J[i])),J[i]));
  check(J[h+1]==mathnf(M*J[1]),"principal relation");
  for(i=1,h,check(denominator(J[i]^-1*X*J[i])==1,"CM stability"));
  my(vals=vector(h,i,F[which(J[i])]));
  print("orbit ",[d,vector(h,i,inn(J[i])),vals]);
  [J,Z,h]
};
\\ Lift a transverse rank-one right ideal by one-variable Hensel steps.
transverse(p,N,Z)={
  my(t,V=pencil(p),g,j);
  for(i=1,p+1,t=V[i]; if(matrank(Mod(concat(mul(t),Z*mul(t)),p))==4,break));
  g=G*t;for(k=1,4,if(g[k]%p,j=k;break));
  for(k=1,N-1,t-=p^k*lift(Mod(normB(t)/p^k,p)/g[j])*U[,j]);
  check(normB(t)%p^N==0,"Hensel");t
};
tower(d,p,N)={
  my([J,Z,h]=orbit(d),t=transverse(p,N,Z),s=lift(sqrt(-d+O(p^N))),m=p^N);
  my(rho=if(h==1,1,lift(Mod(345+s,m)/(345-s))),D=lift(Mod(Z,m)/s),origin=mul(t));
  my(a,W,V,r,b,Y,C);
  check((s^2+d)%m==0,"CM root"); print("root ",[p,N,s,rho,Vec(t)]);
  for(c=1,h,
    r=inn(J[c]); check(r%p!=0 && denominator(r*J[c]^-1)==1,"local unit");
    for(k=1,N,
      b=p^k; W=vector(b-b/p);
      for(i=1,#W,
        a=i+(i-1)\(p-1);
        V=(((a+1)*U+(a-1)*D)*origin)%b;
        Y=mathnf(concat(b*J[c],r*V));
        check(inn(Y)==r*b,"conductor");
        W[i]=F[which(Y)]);
      print("values ",[c,k,W])));
};
