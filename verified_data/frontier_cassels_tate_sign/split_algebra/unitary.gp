emb(e,A,B)=sum(i=0,4,sum(j=0,3,polcoef(lift(polcoef(lift(e),i,'y)),j,'z)*A^i*B^j));
involution(F)={
  my(B=Mod('z,Polrev(F[3],'z)),A=Mod('y,Polrev(F[2],'y)*B^0),S=decode(F[6],A,B), zz=nfgaloisconj(Polrev(F[3],'z)),hb=0);
  for(i=1,#zz,my(c=Mod(zz[i],B.mod));if(c!=B && subst(lift(c),'z,c)==B,hb=c));
  if(!hb,error("missing quartic involution"));
  my(h=t->emb(t,S,hb),T=apply(n->decode(n,A,B),F[5]),E=ellinit([1,-1,1,-8109,-279017]));
  if(h(S)!=A || apply(h,T)!=ellneg(E,T),error("root swap"));
  my(xs=List(),ys=List(),a=A);
  for(i=1,5,for(j=1,4,my(bb=Mod(zz[j],B.mod));listput(xs,emb(T[1],a,bb));listput(ys,[emb(T[1],a,bb),emb(T[2],a,bb)]));a=emb(a,S,B));
  if(a!=A || #Set(xs)!=10 || #Set(ys)!=20,error("orbit size"));
  my(v=Vecrev(lift(hb)),d=denominator(content(v)));[[d,d*v],#Set(xs),#Set(ys),apply(h,T)==ellneg(E,T)];
};

frame(F,u,a,b)={
  my(E=ellinit([1,-1,1,-8109,-279017]),T=apply(n->decode(n,a,b),F[5]),A=matrix(5,5,i,j,if(i==j,[0],apply(n->decode(n,u[i],u[j]),F[4]))));
  [T,A]
};

regularChord(E,A,T,W)={
  if(#W==1 || A[1]==T[1],return(0));
  my(S=elladd(E,A,T));if(#S==1 || W==S,return(0));
  if(W[1]!=S[1],return(chord(E,A,T,W)));
  my(x=W[1],y=W[2],m=(T[2]-A[2])/(T[1]-A[1]));
  m-(3*x^2+2*E.a2*x+E.a4-E.a1*y)/(2*y+E.a1*x+E.a3)
};

constants(E,T,A)={
  my(C=vector(5,i,matrix(5,5,j,k,if(i==j || j==k,1,if(i==k,0,regularChord(E,A[j,k],T,ellneg(E,A[i,j])))))));
  for(i=1,5,for(j=1,5,for(k=1,5,if(i!=k && !C[i][j,k],error("degenerate chord ",[i,j,k,T,A[j,k]])))));
  for(i=1,5,for(j=1,5,if(i!=j,my(k=1);while(k==i || k==j,k++);C[i][j,i]=C[i][j,k]*C[j][i,k])));
  C;
};

fiberStar(F,p)={
  my(E=ellinit([1,-1,1,-8109,-279017]),u=polrootsmod(Polrev(F[1]),p),a=polrootsmod(Polrev(F[2]),p)[1],b=polrootsmod(Polrev(F[3]),p)[1]);
  my(f=frame(F,u,a,b),T=f[1],A=f[2],mT=ellneg(E,T),C=constants(E,T,A),D=constants(E,mT,A));
  my(O=vector(5,i,A[1,i]),W=[0],G,J);
  for(x=0,p-1,my(v=ellordinate(ellinit(E[1..5],p),Mod(x,p)));if(!#v,next);
    W=[Mod(x,p),v[1]];
    G=matrix(5,5,i,j,if(i==j,1,chord(E,A[i,j],T,ellsub(E,W,O[i]))));
    J=matrix(5,5,i,j,if(i==j,1,chord(E,A[i,j],mT,ellsub(E,ellsub(E,W,T),O[i]))));
    if(prod(i=1,5,prod(j=1,5,G[i,j]*J[i,j])),break));
  my(s=matrix(5,5,i,j,if(i==j,1,-1)),H=vector(5,i,if(i==1,1,1/(A[1,i][1]-T[1]))));
  for(i=1,5,for(j=1,5,
    if(i!=j && (G[i,j]*J[i,j]!=A[i,j][1]-T[1] || G[i,j]*G[j,i]!=T[1]-A[i,j][1]),error("pair identity"));
    if(C[1][j,i]*s[i,j]*H[j]!=D[1][i,j]*H[i],error("Hermitian matrix"));
    for(k=1,5,if(D[i][j,k]*s[i,k]!=s[i,j]*s[j,k]*C[k][j,i],error("involution")))));
  [p,lift(W),lift(H),20,125,25]
};
starTests(F)=[fiberStar(F,10529),fiberStar(F,39439)];

counter(F)={
  my(q=polsubcyclo(11,5),fa=factormod(q,5),ga=bnfinit('y^2+1),i=Mod('y,ga.pol),t=(2+i)/(2-i),P=idealprimedec(ga,5));
  my(v=vector(#P,j,idealval(ga,t,P[j])));
  if(#P!=2 || Set(v)!=[-1,1] || poldegree(fa[1,1])!=5,error("division witness"));
  my(k=4,p=10529,ex=matdiagonal([1,p^k,p^k,p^k,p^k]));
  if(matdet(ex)!=p^(4*k),error("sharp determinant"));
  [Vecrev(q),Vecrev(lift(fa[1,1])),v,p,k,valuation(matdet(ex),p)]
};
