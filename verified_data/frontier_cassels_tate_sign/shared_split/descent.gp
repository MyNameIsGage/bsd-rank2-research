vecPol(c,z)=sum(j=1,#c,c[j]*z^(j-1));
fieldData(curve,h,compact=0)={
  my(E=ellinit(curve),fy='y^3+E.b2*'y^2+8*E.b4*'y+16*E.b6);
  my(r=polredabs(fy,1),hY=subst(h,'z,'y),C=polcompositum(hY,r[1],1)[1],red=polredbest(C[1],1));
  my(cf=red[1],a=subst(lift(C[2]),'y,red[2]),theta=subst(lift(r[2]),'y,subst(lift(C[3]),'y,red[2])));
  my(K=bnfinit(h,1),L=bnfinit(cf,1-compact));
  if(subst(h,'z,a)||subst(fy,'y,theta),error("embeddings"));
  my(M=matrix(15,15,i,j,polcoef(lift(a^((j-1)%5)*theta^((j-1)\5)),i-1,'y)),Mi=M^-1);
  [K,L,a,theta,fy,Mi]
};
relNorm(K,fy,Mi,A)={
  my(z=Mod('z,K.pol),cc=Mi*vector(15,j,polcoef(lift(A),j-1,'y))~,f=Mod('x,subst(fy,'y,'x)*z^0));
  my(t=f^0*sum(i=0,4,sum(j=0,2,cc[1+i+5*j]*z^i*f^j)));
  if(type(t)!="t_POLMOD"||variable(t)!='x,error("relative norm input lost its field"));
  norm(t)
};
localSetup(L,w)={
  my(bid=idealstar(L,idealpow(L,w,if(w[1]==2,2*w[3]+1,1)),2));
  my(un=nfbasistoalg(L,idealappr(L,w)),sel=select(i->bid.cyc[i]%2==0,[1..#bid.cyc]));
  if(nfeltval(L,un,w)!=1,error("local uniformizer"));[w,un,bid,sel]
};
loc(L,D,A)={
  my(w=D[1],v=nfeltval(L,A,w),logs=ideallog(L,A/D[2]^v,D[3]));
  Mod(1,2)*concat([v],vector(#D[4],j,logs[D[4][j]]))
};
allLoc(L,ws,A)=concat(apply(w->loc(L,w,A),ws))~;
expandGlobal(B,u)={
  my(a=1);
  for(i=1,matsize(u)[1],if(u[i,2]%2,a*=nfbasistoalg(B,u[i,1])));
  a
};
sclassOrder(B,S)={
  if(!#B.cyc,return(1));
  my(A=matconcat([matdiagonal(B.cyc),Mat(vector(#S,i,bnfisprincipal(B,S[i],0)))]));abs(matdet(mathnf(A)))
};
globalSetup(K,L,fy,Mi,ps,checkunits)={
  my(SK=concat(apply(p->idealprimedec(K,p),ps)),SL=concat(apply(p->idealprimedec(L,p),ps)));
  my(uk=bnfunits(K,SK),ul=bnfunits(L,SL));
  if(checkunits,verifyUnitsData(L,ps,SL,ul[1]));
  my(orders=[sclassOrder(K,SK),sclassOrder(L,SL)]);print("S-class group orders K,L: ",orders);
  if(orders[1]%2==0||orders[2]%2==0,error("extra 2-ideal representatives needed"));
  my(gens=apply(v->expandGlobal(L,v),ul[1]),N=apply(v->relNorm(K,fy,Mi,v),gens),M=matrix(0,#gens),target=#uk[1]);
  forprime(p=3,20000,
    if(setsearch(ps,p),next);
    foreach(idealprimedec(K,p),pr,
      if(sum(j=1,#N,nfeltval(K,N[j],pr)!=0),next);
      my(md=nfmodprinit(K,pr),v=vector(#N,j,Mod(1-issquare(nfmodpr(K,N[j],md)),2)));
      M=matconcat([M;Mat(v)]);if(matrank(M)==target,break(2))
    )
  );
  if(matrank(M)!=target,error("global norm constraints incomplete"));
  print("S-unit candidates ",#gens,", global norm-square kernel ",matsize(matker(M))[2]);
  [gens,matker(M)]
};
rankTwo(curve,h,ps,checkunits=0,compact=0)={
  setrand(2834);my(D=fieldData(curve,h,compact),K=D[1],L=D[2],a=D[3],theta=D[4],fy=D[5],Mi=D[6],glob=globalSetup(K,L,fy,Mi,ps,checkunits),gs=glob[1],V=glob[2],emb=t->subst(lift(t),'z,a));
  foreach(ps,p,my(LP=idealprimedec(L,p),PK=idealprimedec(K,p));
    foreach(PK,pr,
      my(Fac=matrix(#PK,2,i,j,if(j==1,PK[i],PK[i]==pr)),kp=nfbasistoalg(K,idealappr(K,Fac)),W=select(t->nfeltval(L,emb(kp),t)>0,LP),ws=apply(w->localSetup(L,w),W));
      if(sum(j=1,#W,W[j][3]*W[j][4])!=3*pr[3]*pr[4],error("relative prime restriction"));
      my(n=if(p==2,pr[3]*pr[4],0)+#W-1,GL=Mat(vector(#gs,j,allLoc(L,ws,gs[j]))),ss=matrix(matsize(GL)[1],0),d=0);
      my(selected=List(),trial=0);
      my(pad=polrootspadic(fy,p,45),near=List());
      my(G=Mat(apply(t->nfalgtobasis(L,emb(t)),K.zk)),target=nfalgtobasis(L,theta));
      foreach(W,w,if(w[3]*w[4]==pr[3]*pr[4],
        my(m=pr[3]*(valuation(poldisc(fy),p)+6),I=idealpow(L,w,m),sol=matsolvemod(matconcat([G,I]),0,target));
        if(type(sol)!="t_COL",error("local root approximation"));
        my(k=nfbasistoalg(K,sol[1..5]));if(nfeltval(L,emb(k)-theta,w)<m,error("precision"));
        listput(near,k)
      ));
      for(i=1,9000,
        if(d==n,break);trial=i;
        my(X=if(i<100,(i-50),nfbasistoalg(K,vector(5,j,random(64)-32)~)));
        if(i%3==0,X=X/kp^2);if(i%7==0,X=X/kp^4);
        if(i>210 && p!=2 && #near, X=near[1+random(#near)]+kp^(1+random(26))*nfbasistoalg(K,vector(5,j,random(64)-32)~));
        if(i>300 && p==2,
          my(unit=nfbasistoalg(K,vector(5,j,random(64)-32)~),m=random(26));
          X=if(i%4==0 && #pad,lift(pad[1]),if(i%4==1,0,if(i%4==2,4,-4)))+kp^m*unit
        );
        my(val=subst(fy,'y,X));if(!val||!nfislocalpower(K,pr,val,2),next);
        my(v=allLoc(L,ws,emb(X)-theta),S=matconcat([ss,v]),e=matrank(S));
        if(e>d,d=e;ss=S;listput(selected,lift(X)))
      );
      print("p, e, f, factors, expected dimension, reached, trials ",[p,pr[3],pr[4],#W,n,d,trial]);
      if(d<n,print("incomplete local image, skipping this constraint");next);
      my(ann=if(n,matker(ss~)~,matid(matsize(GL)[1])),rel=ann*GL*V);V=V*matker(rel);
      print("witness x polys ",Vec(selected));print("remaining dimension ",matsize(V)[2])
    )
  );
  print("upper using finite conditions ",matsize(V)[2]);
  if(L.sign[1],my(rr=polrootsreal(fy),cut=if(#rr==1,ceil(rr[1])+1,floor((rr[1]+rr[2])/2)));
    if(polsturm(fy,[-oo,cut])!=1,error("smallest real root not isolated"));
    for(idx=1,L.sign[1],if(nfeltsign(L,theta-cut,idx)<0,my(row=Mat(vector(#gs,j,Mod(nfeltsign(L,gs[j],idx)<0,2))));V=V*matker(row*V)));
    print("after real smallest-root sign ",matsize(V)[2]));
  print("PASS")
};
