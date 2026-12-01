\\ PARI/GP 2.19.1. Invoke with AUDIT_CONDUCTOR=1325 or 13120.
\\ No external symbol, prime, moment or pairing tables are inputs.

check(ok, message) = if(!ok, error(message));
cusp(a,b) = if(b, a/b, oo);

\\ Enumerate the two affine charts of P^1(Z/p^e). A point with unit second
\\ coordinate has representative (i,1); otherwise use (1,p*i).
make_charts(N) = {
  my(F=factor(N), k=matsize(F)[1], mods=vector(k), sizes=vector(k),
     tables=vector(k), cs=vector(k), ds=vector(k));
  for(s=1,k,
    my(p=F[s,1], m=p^F[s,2], positions=m+m/p, inv=vector(m));
    mods[s]=m; sizes[s]=positions;
    cs[s]=vector(positions,i,if(i<=m,i-1,1));
    ds[s]=vector(positions,i,if(i<=m,1,p*(i-m-1)));
    for(j=1,m-1, if(j%p, inv[j+1]=lift(Mod(j,m)^-1)));
    tables[s]=matrix(m,m,i,j,
      if((j-1)%p, ((i-1)*inv[j])%m,
        if((i-1)%p, m+(((j-1)*inv[i])%m)/p, -1))));
  [mods,sizes,tables,cs,ds]
};

make_edges(Z,N,charts) = {
  my([mods,sizes,tables,cs,ds]=charts, k=#mods, n=prod(i=1,k,sizes[i]), edges=vector(n));
  for(key=0,n-1,
    my(t=key, rc=vector(k), rd=vector(k), c,d,st);
    forstep(s=k,1,-1,
      my(i=t%sizes[s]+1); t=t\sizes[s];
      rc[s]=Mod(cs[s][i],mods[s]); rd[s]=Mod(ds[s][i],mods[s]));
    c=lift(chinese(rc)); d=lift(chinese(rd));
    \\ A lift of the projective row to the bottom row of SL_2(Z).
    if(!d, d=N);
    while(gcd(c,d)!=1, c+=N);
    st=gcdext(c,d);
    my(path=[cusp(st[2],c),cusp(-st[1],d)]);
    edges[key+1]=mseval(Z[1],Z[2],path));
  edges
};

\\ Standard continued fraction convergents start at 1/0, 0/1. Successive
\\ determinant signs alternate. Correcting the first column gives an SL_2
\\ representative with bottom row (sign*q_previous, q_current).
farey_symbol(a,b,edges,charts) = {
  my(mods=charts[1], sizes=charts[2], tables=charts[3], u=0,v=1,sgn=1,
     x=b,y=a,total=0,e,k,t,key,c);
  while(1,
    key=0; c=sgn*u;
    for(s=1,#mods, key=key*sizes[s]+tables[s][c%mods[s]+1,v%mods[s]+1]);
    total+=edges[key+1];
    if(!y,return(total));
    k=x\y; t=x%y; x=y; y=t; t=k*v+u; u=v; v=t; sgn=-sgn);
};

\\ Independent check of the sign/period on two nonzero closed paths.
\\ For gamma=[a,*;N,d], z=(-d+i)/N gives gamma*z=(a+i)/N.
period_controls(E,Z,N) = {
  my(K=8*N, an=ellan(E,K), nchecked=0, rho=exp(-2*Pi/N), omega=E.omega[1],
     bound=4*rho^(K+1)/((1-rho)*omega));
  for(a=2,100,
    if(gcd(a,N)>1,next);
    my(exact=mseval(Z[1],Z[2],[oo,a/N]));
    if(!exact,next);
    my(d=lift(Mod(a,N)^-1), z1=rho*exp(2*Pi*I*a/N), z0=rho*exp(-2*Pi*I*d/N),
       f1=0,f0=0);
    forstep(n=K,1,-1, f1=(f1+an[n]/n)*z1; f0=(f0+an[n]/n)*z0);
    my(gap=abs(real(f1-f0)/omega-exact));
    check(gap<bound+10^-22 && bound<10^-15,"period control");
    print("PERIOD | ",[a,d,exact,K,gap,bound]);
    nchecked++; if(nchecked==2,break));
  check(nchecked==2,"insufficient nonzero period controls");
};

least_generator(r) = {
  my(F=factor(r-1)[,1]);
  for(g=2,r-1, if(vecmin(vector(#F,j,Mod(g,r)^((r-1)/F[j])!=1)),return(g)));
  error("primitive root")
};
log7(a,z) = {
  for(i=0,6,if(z^i==a,return(i)));
  error("value outside mu_7")
};

\\ Full rational 7-torsion is verified again via all 24 x-roots of psi_7.
\\ A nontrivial Weil pairing selects an independent ordered torsion basis.
pairing_data(Er,P,Q,r,g) = {
  my(roots=polrootsmod(elldivpol(Er,7),r), z=Mod(g,r)^((r-1)/7),
     t1,t2,e=0, cols=matrix(2,2), basis, pts=[P,Q]*Mod(1,r));
  check(#roots==24,"division polynomial splitting");
  t1=[roots[1],ellordinate(Er,roots[1])[1]];
  for(i=2,#roots,
    t2=[roots[i],ellordinate(Er,roots[i])[1]];
    e=log7(ellweilpairing(Er,t1,t2,7),z); if(e,break));
  check(e!=0 && ellmul(Er,t1,7)==[0] && ellmul(Er,t2,7)==[0],"torsion basis");
  basis=[t1,t2];
  for(i=1,2,for(j=1,2,
    cols[i,j]=log7(elltatepairing(Er,basis[i],pts[j],7)^((r-1)/7),z)));
  [lift((Mod(matdet(cols),7)/e)^2),e,cols]
};

moments(r,g,edges,charts) = {
  my(labels=Vecsmall(vector((r-1)/2)), a=1,j=0, bins=vector(7));
  \\ -1 belongs to the kernel of the seven-fold logarithm. Fill only the
  \\ positive half and use evenness to count the a and -a terms together.
  for(i=0,(r-1)/2-1,
    labels[min(a,r-a)]=j+1;
    a=(a*g)%r; j=(j+6)%7);
  check(vecmin(labels)>0,"empty logarithm bin label");
  for(a=1,#labels, bins[labels[a]]+=2*farey_symbol(a,r,edges,charts));
  check(vecsum(bins)==0,"augmentation");
  bins
};

audit(N) = {
  my(cfg=if(N==1325,[[0,1,1,-8,-6],[-2,2],[8,22],1],
         if(N==13120,[[0,0,0,-7,36],[0,6],[9/4,45/8],3],error("unknown curve"))));
  my([model,P,Q,pred]=cfg,E=ellinit(model),Z,charts,edges,ind=0,dep=0,num=0,
     cand=0,surv=0,t0=getwalltime());
  check(ellglobalred(E)[1]==N && ellisoncurve(E,P) && ellisoncurve(E,Q),"model or points");
  print("PARI ",version(),"; conductor ",N,"; model ",model,"; points ",[P,Q],"; q=7");
  print("RULE: increasing eligible primes until >=5 independent and >=1 dependent.");
  Z=msfromell(E,1);
  period_controls(E,Z,N);
  charts=make_charts(N); edges=make_edges(Z,N,charts);
  print("EDGES | ",#edges," | elapsed_ms ",getwalltime()-t0);
  for(d=2,85,for(a=1,d-1,if(gcd(a,d)==1,
    check(farey_symbol(a,d,edges,charts)==mseval(Z[1],Z[2],[oo,a/d]),"Farey control"))));
  print("FAREY | all reduced fractions 0<a/d<1, d<=85 agree with mseval");
  forstep(r=99,6000000,98,
    if(!isprime(r) || N%r==0,next); cand++;
    my(groupord=r+1-ellap(E,r)); if(groupord%49,next); surv++;
    my(Er=ellinit(model,r),cyc=ellgroup(Er));
    if(#cyc!=2 || cyc[2]%7,next);
    my(g=least_generator(r),pd=pairing_data(Er,P,Q,r,g),w2=pd[1],bins=moments(r,g,edges,charts),
       H=sum(j=0,6,binomial(j,2)*bins[j+1]), h=lift(Mod(H,7)),
       ratio=if(w2,lift(Mod(h,7)/w2),"-"));
    check(denominator(H)==1 && h==(pred*w2)%7,"quadratic prediction");
    if(w2,ind++,dep++);num++;
    print("ROW | ",[r,g,groupord,cyc,pd[2],pd[3],bins,H,h,w2,ratio]);
    if(ind>=5 && dep>=1,break));
  check(ind>=5 && dep>=1,"sample incomplete");
  print("PASS | ",[N,cand,surv,num,ind,dep]," | elapsed_ms ",getwalltime()-t0)
};
iferr(audit(eval(getenv("AUDIT_CONDUCTOR"))),err,print("FAIL | ",err);quit(1));
quit(0);
