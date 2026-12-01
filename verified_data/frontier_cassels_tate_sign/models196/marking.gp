\\ Fisher-Sadek (3), evaluated on the first jet in the pointed chart.
omegaPhi(row,Q,P,dP)={
  my(R=matrix(10,5,i,j,row[5*i-5+j]),dpf=matrix(5,5,i,j,(-1)^(i-1)*2*(Q[i]*P)[j]));
  my(indices=List());for(i=1,4,for(j=i+1,5,listput(indices,[i,j])));
  for(i=1,4,for(j=i+1,5,
    my(bij=P[i]*dP[j]-P[j]*dP[i]);if(bij==0,next);
    my(L=select(k->k!=i && k!=j,[1..5]),perm=concat([i,j],L),sgn=(-1)^sum(a=1,4,sum(b=a+1,5,perm[a]>perm[b])),idx=L[2]);
    my(U=matrix(5,5));for(k=1,10,my(u=indices[k][1],v=indices[k][2]);U[u,v]=R[k,idx];U[v,u]=-U[u,v]);
    my(den=sgn*dpf[,L[1]]~*U*dpf[,L[3]]);if(den,return(bij/den))));
  error("no nonzero differential chart");
};
transportPoint(F,E,T)={
  if(T==[0],return([0]));
  my(s=5*T[1],x1=subst(xMap,'y,s),Y=subst(yMap,'y,s)*(2*T[2]+F.a1*T[1]+F.a3));
  [x1,(Y-E.a1*x1-E.a3)/2];
};
mappedResidual(row,Q,chart,E)={
  my(W=ellinit(chart[1]),U=chart[2],u=-1/omegaPhi(row,Q,chart[3],chart[4]));
  if(W.c4*u^4!=E.c4 || W.c6*u^6!=E.c6,error("differential-scaled invariants mismatch"));
  my(xx=u^2*(U[1]+W.b2/12)-E.b2/12, yy=(u^3*(2*U[2]+W.a1*U[1]+W.a3)-E.a1*xx-E.a3)/2);
  if(!ellisoncurve(E,[xx,yy]),error("signed map off target"));
  [[xx,yy],u];
};
signedRows(rowset,vs,p)={
  my(E=ellinit(modelE,p),F=ellinit(modelF,p),tors=List(),f=elldivpol(F,5));
  if(E.j==0 || E.j==1728,error("special j"));
  foreach(polrootsmod(f,p),xx,foreach(ellordinate(F,xx),yy,listput(tors,[xx,yy])));
  if(#tors!=24,error("split prime required"));
  my(res=vector(#rowset));
  for(i=1,#rowset,my(row=rowset[i],Q=forms(row),P=firstPoint(Q,p),chart=pointedChart(Q,P));
    my(rat=[0]);for(k=1,#vs[i],rat=elladd(F,rat,ellmul(F,points[k],vs[i][k])));
    my(ref=vector(24,j,if(rat==[0],Mod(1,p),elltatepairing(F,tors[j],rat,5)^((p-1)/5))^2));
    my(Tgt=if(#chart,mappedResidual(row,Q,chart,E)[1],[0]));
    my(obs=vector(24,j,if(Tgt==[0],Mod(1,p),elltatepairing(E,transportPoint(F,E,tors[j]),Tgt,5)^((p-1)/5))));
    my(plus=obs==ref,minus=obs==apply(a->1/a,ref));
    if(!plus && !minus,error(Str("signed model inconsistent ",i)));
    if(plus!=minus,res[i]=if(plus,1,-1));
    print("signed ",[i,p,res[i],lift(P~),lift(Tgt),lift(obs[1]),sum(j=1,24,obs[j]!=1)]));
  res;
};
