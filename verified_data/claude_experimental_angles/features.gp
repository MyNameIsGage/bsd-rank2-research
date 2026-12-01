/* Direction 1 feature extractor. Input: a vector of minimal ainvs; output one ';'-separated row per curve.
   Features are arithmetic/geometric invariants that do NOT include L-values, periods or regulators
   (those are written separately as positive-control columns). */
default(parisize,10^9); default(parisizemax,4*10^9); default(realprecision,38);
nonsurj(E,p)={my(c=0,a,N=ellglobalred(E)[1]);
  forprime(l=3,600, if(N%l==0||l==p,next); a=ellap(E,l);
    if(p==2, if(a%2==1,c++), if(kronecker(a^2-4*l,p)==-1 && a%p!=0, c++)));
  c==0};
feat(a,withmd)={my(E=ellinit(a),gr=ellglobalred(E),N=gr[1],F=gr[4],tam=gr[3],loc,ls,kod,md,iso,isod,
    c4=E.c4,c6=E.c6,D=E.disc,j=E.j,tor=elltors(E)[1],ns=vector(6),mxc=1,nadd=0,nmult=0,nneg=0,w);
  loc=gr[5]; for(i=1,#F~, my(p=F[i,1],c=loc[i][4],k=loc[i][2]); mxc=max(mxc,c);
     if(F[i,2]>=2,nadd++,nmult++); if(ellrootno(E,p)==-1,nneg++));
  md=if(withmd, ellmoddegree(E), -1); if(type(md)=="t_VEC", md=md[1]);
  iso=ellisomat(E); isod=if(type(iso)=="t_VEC", #iso[1], 1);
  my(mxiso=if(type(iso)=="t_VEC", vecmax(iso[2][1,]), 1));
  my(P=[2,3,5,7,11,13]); for(i=1,#P, ns[i]=nonsurj(E,P[i]));
  w=ellrootno(E);
  Str(N,";",#F~,";",nadd,";",nmult,";",tam,";",mxc,";",tor,";",w,";",nneg,";",
      log(abs(D)),";",log(max(abs(c4)^3,c6^2)),";",if(denominator(j)==1&&j==0,0,log(max(abs(numerator(j)),denominator(j)))),";",
      md,";",isod,";",mxiso,";",ns,";",[ellap(E,2),ellap(E,3),ellap(E,5),ellap(E,7),ellap(E,11),ellap(E,13)],";",
      ellbsd(E))};
