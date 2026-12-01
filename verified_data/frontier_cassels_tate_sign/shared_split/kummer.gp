read("../models196/geometry.gp");read("../models196/marking.gp");
tate(C,T,A,p)=if(A==[0],Mod(1,p),elltatepairing(C,T,A,5)^((p-1)/5));
weights(n,row,h,nums,den,first,second,modelE,modelF,xMap,yMap)={
  my(K=Polrev(h,'z),z=Mod('z,K),Q=forms(row),Pt=apply(c->subst(Polrev(c,'z),'z,z)/den,nums)~,E=ellinit(modelE),E0=E,Fl=ellinit(modelF),Phi=elldivpol(Fl,5));
  my(A=mappedResidual(row,Q,pointedChart(Q,Pt),E)[1],P=if(n==2834,[[-10,109],[-28,45]],[[2,26],[-1,5]]));
  my(r=if(n==2834,2,3),W=matrix(0,r),records=List());
  forprime(p=7,1000000,
    if(p%5!=1||n%p==0||ellap(Fl,p)%5!=2||(#polrootsmod(Phi,p)!=12),next);
    if((denominator(content(xMap))*denominator(content(yMap))*denominator(content(lift(A[1])))*denominator(content(lift(A[2]))))%p==0,next);
    my(roots=polrootsmod(Polrev(h),p));if(!#roots,next);
    my(F=ellinit(modelF,p),C=ellinit(modelE,p),xs=polrootsmod(Phi,p),ts=apply(x->[x,ellordinate(F,x)[1]],xs),T=ts[1],U=select(a->ellweilpairing(F,T,a,5)!=1,ts)[1],g=ellweilpairing(F,T,U,5));
    my(pts=apply(b->apply(v->subst(lift(v),'z,b),A),roots));if(sum(i=1,#pts,!ellisoncurve(C,pts[i])),error("quintic specialization"));
    my(L=List());foreach([T,U],S,
      my(s=5*S[1],X= subst(xMap,'y,s),Y=subst(yMap,'y,s)*(2*S[2]+F.a1*S[1]+F.a3),ES=[X,(Y-C.a1*X-C.a3)/2]);
      my(row=vector(r,i,Mod(znlog(if(i<=2,tate(F,S,P[i],p)^2,tate(C,ES,[-14967,7490],p)),g,5),5)));
      my(owner=first[1]*row[1]+first[2]*row[2],got=apply(b->znlog(tate(C,ES,b,p),g,5),pts));
      if(sum(j=1,#got,Mod(got[j],5)!=owner),error("owner marked specialization"));
      W=matconcat([W;Mat(row)]);listput(L,[lift(row),lift(owner),lift(second[1]*row[1]+second[2]*row[2])])
    );
    listput(records,[p,Vec(lift(roots)),Vec(L)]);if(matrank(W)==r,break)
  );
  if(matrank(W)!=r,error("rank test incomplete"));[r,Vec(records)]
};
