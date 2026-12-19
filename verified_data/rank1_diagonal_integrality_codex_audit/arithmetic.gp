\\ Independent arithmetic checks. GP 2.19.1. No elldata tables needed.
default(realprecision,38);
curvecheck(E,P,D)={
  my(R=ellglobalred(E),N=R[1],M=msinit(N,2,1),C=mslattice(M,mscuspidal(M)),A=matinverseimage(C,mshecke(M,2)*C));
  my(T=A-ellap(E,2),v=matkerint(T),w=matkerint(T~));
  if(matsize(v)[2]!=1 || denominator(A)!=1,error("not simple"));
  my(proj=v*(w~*v)^-1*w~);
  if(proj^2!=proj || T*proj!=0 || proj*T!=0,error("projector"));
  my([plus,z]=msfromell(E,1),[minus,y]=msfromell(E,-1),L=ellminimalmodel(elltwist(E,D)),b=-D);
  my(tw=sum(i=1,b-1,kronecker(D,i)*mseval(minus,y,[oo,i/b])));
  print("model ",[N,E.disc,E.j,ellrootno(E),R[3],elltors(E)[1],ellrank(E)[1..2],ellmoddegree(E),denominator(proj),mseval(plus,z,[oo,0])]);
  print("twist ",[D,tw,ellglobalred(L)[1],ellglobalred(L)[3],elltors(L)[1],ellL1(L),ellL1(L)/L.omega[1]]);
  forprime(p=5,13,
    my(a=ellap(E,p),m=p+1-a,F=truncate(ellformallog(E,14)),logs=vector(2,i,my(W=ellmul(E,P[i],m));subst(F,x,-W[1]/W[2])/m));
    my(l,irr); forprime(t=2,97,if(t!=p && kronecker(ellap(E,t)^2-4*t,p)==-1,l=t;irr=ellap(E,t);break));
    if(l==0,error("no witness"));
    my(H=ellpadicheightmatrix(E,p,10,P),G=H[1]-ellpadics2(E,p,10)*H[2],reg=matdet(G),ref=ellpadicregulator(E,p,10,P));
    if(valuation(reg-ref,p)<6,error("height convention"));
    print("local ",[N,p,a,m,l,irr,vector(2,i,valuation(logs[i],p)),vector(2,i,lift(logs[i]/p+O(p^3))),valuation(reg,p),lift(reg/log(1+p+O(p^8))^2+O(p^3))]));
};
ordclass(d,p)={
  my(f=qfbred(qfbprimeform(d,p)),t=f);for(i=1,100,if(component(t,1)==1,return(i));t=qfbcomp(t,f));error("large order")
};
candidates(E)={
  my(pr=[5,7,11,13]);
  for(b=3,1000,
    my(d=-b);
    if(!isfundamental(d) || kronecker(d,389)!=-1 || vecmin(vector(4,i,kronecker(d,pr[i])))!=1,next);
    my([M,v]=msfromell(E,-1),sumtw=sum(i=1,b-1,kronecker(d,i)*mseval(M,v,[oo,i/b])));
    print("field ",[d,qfbclassno(d),vector(4,i,ordclass(d,pr[i])),sumtw]));
};
scan(E)={
  my(t=ellan(E,100000),counts=matrix(2,4),e1=List(),cube=List(),irr=List(),raw=List(),sup=List());
  forprime(p=5,100000,
    if(p==389,next);
    my(a=t[p],k=kronecker(-139,p),j=if(k==-1,1,k==0,2,if(ordclass(-139,p)==1,3,4)));
    counts[1+(a==0),j]++;
    if(a==0,listput(sup,p));
    if(j==3 && a && #irr<5,listput(irr,p));
    if(j==4 && a,
      if((a^2-1)%p==0,listput(e1,[p,a]));
      if((a^2+a+1)%p==0,listput(cube,[p,a])));
    listput(raw,[p,a]));
  print("counts ",[Vec(counts[1,]),Vec(counts[2,])]);
  print("exceptions ",[Vec(e1),Vec(cube),Vec(irr),Vec(sup)]);
  print("traces ",Vec(raw));
};
E=ellinit([0,1,1,-2,0]);A433=ellinit([1,0,0,0,1]);
curvecheck(E,[[0,0],[1,0]],-139);
curvecheck(A433,[[0,1],[-1,1]],-7);
candidates(E);
scan(E);
