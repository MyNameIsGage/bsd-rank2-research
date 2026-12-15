\\ Input consists only of validated integer vectors and a restricted Cremona label.
default(realprecision,60);
check(ok,msg)=if(!ok,error(msg));
valunit(x,p)={
  my(v=valuation(x,p));
  check(x!=0 && padicprec(x,p)>=v+3,"unresolved valuation or unit");
  [v,lift(Mod(x/p^v,p^3))];
};

height_data(E,P,p,n,a,r,tam,tor,sha,k)={
  my(al=select(z->valuation(z,p)==0,polrootspadic('x^2-a*'x+p,p,n))[1]);
  my(logg=log(1+p+O(p^n)),eps=(1-1/al)^2,H,R,D,B);
  if(r,
    R=ellpadicregulator(E,p,n,P)/logg^r;
    H=ellpadicheightmatrix(E,p,n,P);
    D=matdet((H[1]-ellpadics2(E,p,n)*H[2])/logg);
    check(valunit(R,p)==valunit(D,p),"height projection mismatch"),
    R=1+O(p^n));
  B=tam*eps*R/tor^2;
  if(sha>0,
    B*=sha;
    check(valuation(B,p)>=0 && padicprec(B,p)>=k,"nonintegral or unresolved product"));
  [lift(Mod(al,p^k)),valunit(eps,p),valunit(R,p),if(sha>0,lift(Mod(B,p^k)),-1)];
};

arithmetic(model,p,k,want,hints)={
  my(E,red,N,a,tor,ci,tam,bounds,r,P,arch,ratio,sha=0,h1,h2,ell=0,wit=[],F,pr,prec);
  check(isprime(p) && p>=3,"p must be an odd prime");
  E=ellinit(model); check(#E,"singular curve");
  E=ellminimalmodel(E); red=ellglobalred(E); N=red[1]; a=ellap(E,p);
  tor=elltors(E)[1]; tam=red[3]; ci=if(E.disc>0,2,1);
  print("version ",version());
  print("curve ",[Vec(E)[1..5],N,E.disc,ci,tor,tam,a,ellrootno(E),factor(N)[,1]~,factor(N)[,2]~]);
  if(N%p==0 || a%p==0,return());
  if(#hints,check(vecmin(ellisoncurve(E,hints)),"catalog points"));
  iferr(bounds=ellrank(E,0,hints),e,
    if(want<0,error("ellrank unavailable, specify --rank"));
    bounds=[-1,-1,0,[]]);
  r=if(want<0,bounds[1],want);
  if(want<0,check(bounds[1]==bounds[2],"rank unresolved, specify --rank"));
  check(r>=0,"degree");
  print("rank ",[bounds[1],bounds[2],r]);
  F=factor(N);
  for(i=1,matsize(F)[1],
    if(F[i,2]==1 && valuation(E.disc,F[i,1])%p,ell=F[i,1];break));
  if(p>=5 && ell,
    forprime(t=2,5000,
      if(N%t && t!=p,
        pr=ellap(E,t);
        if(kronecker(pr^2-4*t,p)==-1,wit=[ell,valuation(E.disc,ell),t,pr,pr^2-4*t];break))));
  print("image ",wit);
  if(issquarefree(N),print("isogeny_lcm ",lcm(concat(Vec(ellisomat(E,0,1)[2])))));
  if(bounds[1]!=r || bounds[2]!=r,return());
  P=bounds[4];
  if(#P!=r,return());
  if(r,iferr(P=ellsaturation(E,P,max(16,p+1)),e,return()));
  check(#P==r && (!r || vecmin(ellisoncurve(E,P))),"point verification");
  print("basis ",apply(Q->apply(x->[numerator(x),denominator(x)],Q),P));
  iferr(arch=ellanalyticrank(E),e,return());
  ratio=arch[2]/(r!*ellbsd(E)*if(r,matdet(ellheightmatrix(E,P)),1));
  if(arch[1]==r && ratio>0 && abs(ratio-round(ratio))<10^-30 && issquare(round(ratio)),sha=round(ratio));
  print("analytic_rank ",arch[1]); print("quotient ",Str(ratio));
  print("sha ",sha);
  prec=12+2*r;
  h1=height_data(E,P,p,prec,a,r,tam,tor,sha,k);
  h2=height_data(E,P,p,prec+5,a,r,tam,tor,sha,k);
  check(h1==h2,"height precision mismatch");
  print("heights ",h1);
};

\\ Projective coset representatives chosen by the caller, at any level.
\\ m=0 represents infinity. Test the sign involution using separate GP paths.
mycusp(a,m)=if(m==0,oo,a/m);
mytranslate(x,t,p)=if(x==oo,oo,if(t==p,p*x,(x+t)/p));
pairvalue(M,P,x,y)={
  my(v=mseval(M,P,[x,y]));
  check(v==mseval(M,P,[if(x==oo,oo,-x),if(y==oo,oo,-y)]),"evenness");
  v;
};
start_symbols(model,p)={
  my(E=ellinit(model),M,P);
  [M,P]=msfromell(E,1);
  check(denominator(P)%p,"nonintegral plus symbol at p");
  print("den ",denominator(P));
  [M,P,ellap(E,p)];
};
edge(S,g,p)={
  my(x=mycusp(g[1],g[3]),y=mycusp(g[2],g[4]),v,B,d);
  v=pairvalue(S[1],S[2],x,y);
  B=vector(p+1,i,pairvalue(S[1],S[2],mytranslate(x,i-1,p),mytranslate(y,i-1,p)));
  check(vecsum(B)==S[3]*v,"exact Hecke trace");
  d=denominator(concat([v],B)); check(d%p,"nonintegral row at p");
  print("row ",[d,d*v,d*B]);
};
