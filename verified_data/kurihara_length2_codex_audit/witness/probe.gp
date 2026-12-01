\\ Independent witness controls. Raw outputs use one JSON-compatible vector per line.
check(x,msg)=if(!x,error(msg));
cusp(a,b)=if(b,a/b,oo);
\\ A unimodular edge with lower row (c,1) is the path (1/c,0).
\\ The remaining chart, with lower row (1,0), gives (0,infinity).
edges(M,S)=concat(vector(389,k,mseval(M,S,[cusp(1,k-1),0])),[mseval(M,S,[0,oo])]);
cfsymbol(a,r,V) = {
  my(x=r,y=a,u=0,v=1,sgn=1,s=0);
  while(1,
    my(idx=if(v%389,lift(Mod(sgn*u,389)/v)+1,390));
    s+=V[idx]; if(!y,return(s));
    my(d=x\y,rem=x%y); x=y;y=rem;rem=u+d*v;u=v;v=rem;sgn=-sgn);
};
\\ Deterministic torsion basis, independently of the grouping of archived reductions.
localpair(Er,q,r,g,n) = {
  my(U=[],V=[],e=0,z=Mod(g,r)^((r-1)/q),F=factor(n));
  for(k=0,500,
    my(ab=ellordinate(Er,Mod(k,r))); if(!#ab,next);
    my(R=[Mod(k,r),ab[1]],o=ellorder(Er,R,[n,F]));if(o%q,next);
    my(T=ellmul(Er,R,o/q));check(ellmul(Er,T,q)==[0] && T!=[0],"torsion order");
    if(!#U,U=T;next);
    my(un=ellweilpairing(Er,U,T,q));
    if(un!=1,V=T;e=znlog(un,z,q);break));
  check(#V && e,"independent torsion");
  my(pts=[[0,0],[1,0]]*Mod(1,r),basis=[U,V],A=matrix(2,2,i,j,
    znlog(elltatepairing(Er,basis[i],pts[j],q)^((r-1)/q),z,q)));
  my(w2=lift((Mod(matdet(A),q)/e)^2));
  print("pair ",[lift(U),lift(V),e,Vec(A[1,]),Vec(A[2,]),w2,(-2*w2)%q]);
};
audit(q,r) = {
  my(E=ellinit([0,1,1,-2,0]),Er=ellinit(E[1..5],r),g=2);
  check(isprime(q) && isprime(r),"primality");check(E.disc%q && E.disc%r,"good");
  my(F=factor(r-1));while(znorder(Mod(g,r),[r-1,F])!=r-1,g++);
  my(aq=ellap(E,q),ar=ellap(E,r),group=ellgroup(Er),u=znlog(Mod(389,r),Mod(g,r),[r-1,F]));
  print("local ",[q,r,aq,q+1-aq,ar,group,g,u,(r-1)%(2*q^2)]);
  check(#group==2 && group[1]%q==0 && group[2]%q==0 && (r-1)%(2*q^2)==0,"eligibility");
  my(m=(r-1)/2,c=(-u)%m,M,S);[M,S]=msfromell(E,1);
  my(V=edges(M,S));print("edges ",V);
  my(fixed=List());
  for(t=0,1,if((c+t*m)%2==0,listput(fixed,(c+t*m)/2)));
  for(i=1,#fixed,my(k=fixed[i],a=lift(Mod(g,r)^k),z=mseval(M,S,[oo,a/r]));check(cfsymbol(a,r,V)==z,"fixed cochain");print("fixed ",[k,a,z]));
  my(zeta=Mod(g,r)^((r-1)/q));
  for(j=0,q-1,for(s=1,4,
    my(b=(3141592653*(1+j+271*s)^3+2718281829*(s+7)^5)%(m/q),k=b*q+j,
       a=lift(Mod(g,r)^k),t=lift(-1/Mod(389*a,r)),v=mseval(M,S,[oo,a/r]),
       w=cfsymbol(a,r,V),neg=mseval(M,S,[oo,(r-a)/r]),fr=mseval(M,S,[oo,t/r]));
    check(v==w && v==neg && v==fr,"sampled symbols");
    check(Mod(t,r)^((r-1)/q)==zeta^((c-k)%q) && Mod(a,r)^((r-1)/q)==zeta^j,"bin readback");
    print("sample ",[k,a,t,(-k)%q,(-(c-k))%q,v,w,fr,neg])));
  localpair(Er,q,r,g,r+1-ar);
  print("end ",[q,r]);
};
audit(eval(getenv("KURI_Q")),eval(getenv("KURI_R")));
quit
