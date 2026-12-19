\\ Requires local.gp. Difference polarization, bordered determinant.
den(P)=sqrtint(denominator(P[1]))
direct(P,b,L)={
  my(u=-P[1]/P[2],d=den(P));
  require(v3(u)>0 && d^2==denominator(P[1]),"domain");
  2*log((d/u+O(3^36))/subst(b,t,u+O(3^36)))/L
}
gram(E,B,n,L)={
  my(b=ratio(E,canonical(E),32),W=apply(P->ellmul(E,P,n),B));
  require(v3(b)>=0,"height sigma");
  my(h=apply(P->direct(P,b,L),W));
  matrix(#B,#B,i,j,if(i==j,h[i],(h[i]+h[j]-direct(ellsub(E,W[i],W[j]),b,L))/2))/n^2
}
data(E,B,p,m)={
  my(L=log(1+p+O(p^34)),s=ellpadics2(E,p,35),H=ellpadicheightmatrix(E,p,34,B));
  my(G=(H[1]-s*H[2])/L, z=apply(P->ellpadiclog(E,p,34,ellmul(E,P,m))/m,B)~);
  my(R=matdet(G),K=-matdet(matconcat([G,z;z~,0])));
  require(valuation(H[2]+z*z~,p)>=23,"second component");
  require(padicprec(R,p)>valuation(R,p) && padicprec(K,p)>valuation(K,p),"uncertain valuation");
  [G,z,R,K,L,H,s]
}
\\ Check all choices of pivot. Columns are 3 times the pivot, then
\\ lifts adjusted with signed residues in {-1,0,1}.
column(E,B,M,G,z,sp)={
  my(C=ellinit(E[1..5],3), r=#B, count=0);
  my(J=apply(P->if(v3(P[1])<0,[0],ellmul(C,Mod(P,3),M)),B));
  for(i=1,r,if(J[i]!=[0],
    my(T=ellneg(C,J[i]),c=if((C.a1-slope(C,T))==M,1,if((C.a1-slope(C,T))==-M,2,0)),D=matid(r));
    require(c==1 || c==2,"unit");
    for(j=1,r,if(i!=j,D[i,j]=if(J[j]==J[i],-1,if(J[j]==T,1,0))));
    D[i,i]=3;
    my(A=D~*G*D,w=D~*z/3);
    require(v3(A)>=0 && v3(w)>=0 && v3(A[,i]-c*w)>=1 && (v3(w[i])>0)==sp,"column");
    count++
  ));
  count>0
}
miller(E,U,V)={
  my(T=ellneg(E,U),a=slope(E,T),line=P->P[2]-T[2]-a*(P[1]-T[1]));
  my(q=line(ellneg(E,V))/line(V),f=den(elladd(E,U,V))/den(ellsub(E,U,V)));
  require((q*f^3)^2==1,"Miller quotient")
}
deep(label,E,B,m,T=[])={
  my(M=m/3,gd=ellglobalred(E),sp=localtest(E,m));
  foreach(gd[5],g,M=lcm(M,g[4]));
  require(M%3!=0 && gd[3]%3!=0,"Tamagawa");
  my(G,z,R,K,L,H,s);
  [G,z,R,K,L,H,s]=data(E,B,3,m);
  my(n=3*M,err=v3(gram(E,B,n,L)-G),a=v3(R),k=v3(K));
  require(err>=23 && a>=-2 && k>=0,"Gram");
  my(sh=apply(u->matdet((H[1]-(s+u)*H[2])/L)-R,[1,3,-1/12]));
  require(apply(v3,sh)==[k-1,k,k-2] && v3(sh-K/L*[1,3,-1/12])>=20,"shifts");
  if(#T==0,
    my(W=ellmul(E,B[1],n),u=-W[1]/W[2],naive=n*z[1]-u-E.a1*u^2/2);
    my(corr=naive-(E.a1^2+E.a2)*u^3/3);
    require(v3(n^2*G[1,1]+(numerator(W[1])^2-1)/3)>=1 && v3(corr)>=3 && (v3(u)!=1 || v3(naive)==2),"Fermat/log");
    require(column(E,B,M,G,z,sp) && ((k>=1)==(a>=-1 || sp)),"criterion");
    require((sp || a!=-1 || k==1) && (!sp || a< -1 || k>=2),"refinements");
    print("rank3 ",label," ",[m,sp,a,k,min(29,err),v3(u),v3(naive),v3(corr)]," ",apply(v3,sh));
    return()
  );
  require(ellorder(E,T)==3 && sp && v3(z)>=2 && v3(G)>=0 && k>=4,"torsion");
  my(active=0);
  for(j=0,8,
    my(Bj=vector(2,i,elladd(E,B[i],ellmul(E,T,(j\3^(i-1))%3))),d=data(E,Bj,3,m));
    require(v3(d[1]-G)>=23 && v3(d[2]-z)>=23 && v3(d[4]-K)>=23,"lift");
    active+=column(E,Bj,M,d[1],d[2],sp)
  );
  require(active==8,"lift index");
  foreach(B,P,miller(E,ellmul(E,T,M),ellmul(E,P,m*M)));
  print("lifts ",label," ",[v3(G),a,apply(v3,z~),k,min(29,err),9-active,active,#B])
}
rankthree(rows)={
  print("rank3 label [m,split,vR,vK,Gram agreement capped at 29,vt,vNaive,vCorrected] [vShift1,vShift3,vShiftE]");
  foreach(rows,q,my(E=ellinit(q[2]));require(#q[3]==3 && vecmin(apply(P->ellisoncurve(E,P),q[3])),"rank3 inputs");deep(q[1],E,q[3],ellcard(ellinit(q[2],3))))
}
scan(rows)={
  print("lifts label [vG,vR,vLogs,vK,Gram agreement capped at 29,index1,index3,Miller tests]");
  print("global label p [Tam,minLog,vG,vR,vK]");
  my(N=matrix(3,6),nd=0);
  foreach(rows,q,
    my(label=q[1],E=ellinit(q[2]),B=q[3],p=q[4],i=(p-1)/2,gd=ellglobalred(E),m=p+1-ellap(E,p));
    require(gd[1]==q[5] && m%p==0 && elltors(E)[1]%p==0 && vecmin(apply(P->ellisoncurve(E,P),B)),"global input");
    my(d=data(E,B,p,m),a=valuation(d[2],p),b=valuation(d[1],p),c=valuation(d[3],p),k=valuation(d[4],p));
    if(gd[3]%p,
      N[i,1]++;require(a>=2 && b>=0 && c>=0 && k>=4,"barrier");
      print("global ",label," ",p," ",[gd[3],a,b,c,k]);
      if(#B==2,deep(label,E,B,m,q[6]);nd++),
      N[i,2]++;N[i,3]+=(a<2);N[i,4]+=(k<4);N[i,5]+=(a<2 && k<4);
      if(N[i,2]<=40,N[i,6]+=(a<2 && k<4));
      if((a<2)!=(k<4) || label=="1862a1", print("control ",label," ",p," ",[gd[3],a,b,c,k]))
    )
  );
  print("p=3,5,7 rows [goodTam,badTam,logFail,kFail,bothFail,bothFailFirst40] ",N);
  require(nd==3 && N[,1]==[18,0,0]~,"counts")
}
