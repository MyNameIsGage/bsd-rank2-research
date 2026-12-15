\\ All calculations use the supplied free lifts. No peer routines are loaded.
must(ok,msg) = if(!ok,error(msg));
digit(t) = if(type(t)=="t_INTMOD",lift(t),lift(polcoef(t.pol,0)));
cut(x,p) = min(12,valuation(x,p));
unit2(x,p) = lift(Mod(x/p^valuation(x,p),p^2));
red(C,P,p) = if(#P==1 || denominator(P[1])%p==0,[0],ellmul(C,Mod(P,p),1));

\\ Lift a nonzero p-torsion point on the special fiber to Z/p^2.
\\ Make the lift exact on a model congruent modulo p^2, then multiply over Q.
split_test(a,C,p) = {
  my(x0,y0,b,U,V);
  for(x=0,p-1, for(y=0,p-1,
    if(!ellisoncurve(C, [x,y]) || ellmul(C,[x,y],p)!=[0], next);
    x0=x; y0=y;
    for(t=0,2*p-1,
      my(Y=y0+p*t);
      b=Y^2+(a[1]*x0+a[3])*Y-x0^3-a[2]*x0^2-a[4]*x0;
      if((b-a[5])%p^2,next);
      U=ellinit(concat(a[1..4],[b]));
      V=ellmul(U,[x0,Y],p);
      if(#V==1,return(1));
      must(valuation(V[1],p)<=-2,"lift");
      return(valuation(V[1],p)<=-4)
    )
  ));
  error("missing torsion lift");
};

\\ Coefficient from a balanced addition tree for (p-1)T. The closing
\\ vertical line for (p-1)T + T adds no slope.
slopes(C,T,n) = {
  if(n==1,return(0));
  my(i=n\2,j=n-i,P=ellmul(C,T,i),Q=ellmul(C,T,j));
  if(i!=j,return(slopes(C,T,i)+slopes(C,T,j)+(P[2]-Q[2])/(P[1]-Q[1])));
  my([X,Y]=P);
  2*slopes(C,T,i)+(3*X^2+2*C.a2*X+C.a4-C.a1*Y)/(2*Y+C.a1*X+C.a3);
};

\\ Choose first nonzero pivot and find kernel vectors by exhaustive search.
kernel_basis(C,B,p,h) = {
  my(I=matid(#B),S=I,V=apply(P->ellmul(C,red(C,P,p),h),B),k=0);
  for(i=1,#V,if(#V[i]>1,k=i;break));
  if(!k,return([0,S]));
  S[,1]=I[,k]; S[,k]=I[,1];
  for(i=2,#V,
    my(U=V[if(i==k,1,i)]);
    for(t=-(p\2),p\2,
      if(ellmul(C,V[k],t)==U,S[,i]-=t*I[,k];break)
    )
  );
  must(abs(matdet(S))==1,"basis");
  [k,S];
};
combine(E,B,v) = {
  my(P=[0]);
  for(i=1,#B,P=elladd(E,P,ellmul(E,B[i],v[i])));
  P;
};
border(A,z) = -matdet(matconcat([A,z;z~,0]));

\\ Rebuild both components by polarizing individual point heights.
measure(E,B,p,m,n,S,k,c,split,M) = {
  my(r=#B,L=log(1+p+O(p^(n+2))),s=ellpadics2(E,p,n));
  my(X=apply(P->ellpadicheight(E,p,n,P),B));
  my(F=matrix(r,r),H=F);
  for(i=1,r, for(j=1,i,
    my(v=if(i==j,X[i],(ellpadicheight(E,p,n,elladd(E,B[i],B[j]))-X[i]-X[j])/2));
    F[j,i]=F[i,j]=v[1]; H[j,i]=H[i,j]=v[2]
  ));
  my(z=apply(P->ellpadiclog(E,p,n,ellmul(E,P,m))/m,B)~);
  must(valuation(H+z*z~,p)>=12,"log component");
  my(G=(F-s*H)/L,R=matdet(G),K=border(G,z));
  my(vr=valuation(R,p),vk=valuation(K,p));
  must(R!=0 && K!=0 && padicprec(K,p)>=vk+6 && padicprec(R,p)>=vr+6,"precision");
  must(valuation(R-ellpadicregulator(E,p,n,B)/L^r,p)>=vr+6,"regulator");
  must(valuation(K-L*(matdet((F-H)/L)-matdet(F/L)),p)>=vk+6,"affine determinant");
  must((vk>=1)==(vr>=-1 || split),"criterion");
  my(e=(k!=0),D=S);
  D[,1]*=p^e;
  my(A=D~*G*D,w=D~*z/p,d=matdet(A),vd=valuation(d,p));
  must(valuation(A,p)>=0 && valuation(w,p)>=0 && vd==2*e+vr,"adapted integrality");
  must(valuation(K-p^(2-2*e)*border(A,w),p)>=vk+6,"basis change");
  my(sn=apply(t->min(12,valuation(t,p)),Vecrev(matsnf(lift(Mod(A,p^12))))));
  must(vecsum(sn)==vd,"Smith precision");
  my(fc=-99,vc=-99,ve=-99,fq=-1);
  if(e,
    must((valuation(w[1],p)>=1)==split,"split equivalence");
    fc=cut(A[,1]-c*w,p);
    my(chi=2*w[1]/c-A[1,1]/c^2,u=(w-A[,1]/c)/p,err=p^2*border(A,u));
    vc=cut(chi,p); ve=cut(err,p);
    must(fc>=1 && (vc>=1)==split && ve>=2,"first column or chi");
    must(valuation(K-d*chi-err,p)>=vk+6,"error decomposition");
    must((vk>=2)==(vd+vc>=2),"second digit");
    if(!vd && split && n>20,
      my(j=2);
      while(j<=r && valuation(w[j],p)>0,j++);
      must(j<=r,"no log unit");
      my(b=lift(Mod(w[1]/(p*w[j]),p)),v=centerlift(Mod(S[,1]-b*S[,j],p)));
      my(W=ellmul(E,combine(E,B,v),p*M),a=numerator(W[1]));
      must(valuation(W[1],p)<=-6,"adjusted W");
      fq=lift(Mod((a^(p-1)-1)/p,p^2));
      must(valuation(K-d*fq/(M*c)^2,p)>=2,"Fermat test")
    ),
    must(vr>=0 && vk>=2,"zero index")
  );
  my(rA=matrank(Mod(A,p)),rG=matrank(Mod(p^(2*e)*G,p)));
  [vr,vk,unit2(R,p),unit2(K,p),cut(s,p),cut(E.b2-12*s,p),cut(A,p),cut(w,p),vd,cut(w[1],p),cut(A[1,1],p),fc,vc,ve,sn,rA,rG,fq];
};

audit(a,B,p,m,N,tam,tor) = {
  my(E=ellinit(a),C=ellinit(a,p),g=ellglobalred(E),L=elltors(E));
  must(N==g[1] && tam==g[3] && L[1]==tor && N*tam%p!=0,"global data");
  must(E.disc==ellminimalmodel(E).disc && vecmin(ellisoncurve(E,B)),"curve");
  must(m==ellcard(C) && m==p+1-ellap(E,p) && valuation(m,p)==1,"special fiber");
  my(h=m/p,M=h,split=split_test(a,C,p),[k,S]=kernel_basis(C,B,p,h),c=0);
  for(i=1,#g[5],M=lcm(M,g[5][i][4]));
  if(k,
    my(T=ellmul(C,red(C,B[k],p),-M));
    c=digit((C.a1-slopes(C,T,p-1))/M);
    must(c>0,"Miller constant")
  );
  my(lo=measure(E,B,p,m,19,S,k,c,split,M),hi=measure(E,B,p,m,29,S,k,c,split,M));
  must(lo[1..17]==hi[1..17],"repeat");
  my(other=-1);
  if(tor%p==0,
    my(U=L[3][1],B2=B);
    must(ellorder(E,U)==p,"torsion order");
    if(!k,B2[1]=elladd(E,B[1],U),
      for(i=1,#B,for(j=0,p-1,
        B2[i]=elladd(E,B[i],ellmul(E,U,j));
        if(ellmul(C,red(C,B2[i],p),h)==[0],break)
      ))
    );
    other=(kernel_basis(C,B2,p,h)[1]!=0);
    must(other==(k==0),"torsion translate");
    for(i=1,#B,must(ellmul(E,B[i],p)==ellmul(E,B2[i],p),"changed lift"));
    my([j,S2]=kernel_basis(C,B2,p,h),c2=0);
    if(j,
      my(Q=ellmul(C,red(C,B2[j],p),-M));
      c2=digit((C.a1-slopes(C,Q,p-1))/M)
    );
    my(again=measure(E,B2,p,m,29,S2,j,c2,split,M));
    must(hi[1..4]==again[1..4],"regulator or contraction changed")
  );
  concat([k!=0,split,if(E.c6,valuation(E.c6,p),99),c,other],hi);
};

\\ Find the actual final rational p-isogeny, including intermediate models.
\\ Return the coordinates of images in the target's listed basis.
edge(a,B,b,V,p) = {
  my(E=ellinit(a),T=elltors(E)[3][1],F=ellisogeny(E,T),v);
  my(U=ellminimalmodel(ellinit(F[1]),&v),C=ellinit(a,p));
  if(U[1..5]!=b,return([]));
  must(ellorder(E,T)==p && ellorder(C,red(C,T,p))==p && valuation(v[1],p)==0,"kernel");
  must(elltors(U)[1]==1 && #B==#V,"target");
  my(r=#V,A=matrix(r,r));
  for(i=1,r,
    my(P=ellchangepoint(ellisogenyapply(F[2],B[i]),v));
    must(ellisoncurve(U,P) && P!=[0],"image");
    forvec(w=vector(r,j,[-12,12]),
      if(combine(U,V,w)==P,A[,i]=w~;break)
    )
  );
  must(matdet(A)!=0,"coordinates");
  [T,ellcard(C)/p,vector(r,i,Vec(A[,i])),abs(matdet(A)),ellglobalred(E)[3]/ellglobalred(U)[3]];
};

\\ Follow-up to e9e6890. Enumerate all nine translates of each rank-two pair.
translates(a,B,p,m,N,tam) = {
  my(E=ellinit(a),U=elltors(E)[3][1],Y=matrix(p,p),V=0);
  for(i=0,p-1,for(j=0,p-1,
    my(Bt=[elladd(E,B[1],ellmul(E,U,i)),elladd(E,B[2],ellmul(E,U,j))]);
    my(out=audit(a,Bt,p,m,N,tam,p));
    Y[i+1,j+1]=out[1];
    if(i+j,must(V==out[6..9],"translate invariants"),V=out[6..9])
  ));
  must(vecsum(Vec(Y*[1,1,1]~))==8,"zero-lift count");
  [vector(p,i,Vec(Y[i,])),V];
};
