\\ Run from any directory with gp -fq /path/to/verify_regulator.gp.
\\ All computations are exact. Each output line is a JSON object.
require(ok,reason) = if(!ok,error(reason));

\\ H_T(Z) has divisor q[O]-q[-T]. Its quotient on Z and Z+X
\\ computes the denominator pairing for the original MT splitting, mod qth powers.
height_function(E, Z, T, q) = {
  my(v=1, U=Z);
  for(k=1,q-1,
    U=elladd(E,U,T);
    if(#U==1 || U[1]==T[1],return(0));
    v*=(U[1]-T[1])^(q-k)
  );
  v
};

finite_height(E, points, X, T, q, r) = {
  if(#T==1,return(Mod(1,r)));
  \\ Move the auxiliary divisor. Every attempted Z is a rational MW reduction.
  for(a=1,12,for(b=1,12,
    my(Z=elladd(E,ellmul(E,points[1],a),ellmul(E,points[2],b)));
    my(U=height_function(E,Z,T,q), V=height_function(E,elladd(E,Z,X),T,q));
    if(U && V,return((U/V)^((r-1)/q)))
  ));
  error("no disjoint translate found")
};

denom(E, X) = {
  require(#X==2,"rational denominator at O");
  my(d=sqrtint(denominator(X[1])));
  require(d^2==denominator(X[1]),"denominator not square");
  d
};

\\ Directly evaluate the global four-denominator formula on small controls.
global_height(E, points, X, Y, q, m, r) = {
  my(V=ellmul(E,Y,q*m));
  for(a=1,12,for(b=1,12,
    my(Z=elladd(E,ellmul(E,points[1],a),ellmul(E,points[2],b)), ZX=elladd(E,Z,X));
    my(d=[denom(E,ZX),denom(E,elladd(E,Z,V)),denom(E,Z),denom(E,elladd(E,ZX,V))]);
    if(vecprod(d)%r,
      return((Mod(d[1]*d[2],r)/(d[3]*d[4]))^((r-1)/q)))
  ));
  error("no rational denominator translate found")
};

as_rows(M) = vector(matsize(M)[1],i,Vec(M[i,]));

plus_bins(M, phi, q, r, g) = {
  my(bins=vector(q), a=1);
  for(k=0,(r-1)/2-1,
    bins[1+k%q]+=2*mseval(M,phi,[oo,a/r]);
    a=a*g%r;
  );
  require(a==r-1 && vecsum(bins)==0,"all-unit coverage or augmentation");
  require(sum(j=0,q-1,((-j)%q)*bins[j+1])%q==0,"linear moment");
  bins
};

\\ At 523 the q-primary group is C27 x C9, so the m-unit shortcut does not apply.
\\ Both actual rational-point columns are small enough for exact denominators.
deeper_ray_control(E, M, phi) = {
  my(q=3, r=523, g=2, Er=ellinit(E[1..5],r), points=[[0,0],[1,0]]);
  my(G=ellgroup(Er), n=vecprod(G), d=n/q^valuation(n,q), root=Mod(g,r)^((r-1)/q));
  require(isprime(r) && (r-1)%q^2==0 && znorder(Mod(g,r))==r-1,"deep ray");
  require(G==[54,9] && d==2,"deep q-primary group");
  my(ord=vector(2,i,ellorder(Er,ellmul(Er,points[i],d))));
  my(T=vector(2,i,ellmul(Er,points[i],d*ord[i]/q)));
  require(ord==[27,9] && ellweilpairing(Er,T[1],T[2],q)!=1,"independent cyclic factors");
  my(B=matrix(2,2));
  for(i=1,2,for(j=1,2,
    my(f=finite_height(Er,points,points[i],T[j],q,r));
    my(t=elltatepairing(Er,T[j],points[i],q)^((r-1)/q));
    require(t*f==1 && f==global_height(E,points,points[i],points[j],q,d*ord[j]/q,r),
            "deep pairing disagrees with global denominators or local Tate pairing");
    B[i,j]=znlog(f,root,q)
  ));
  my(Jdisc=lift(Mod(matdet(B),q)*(n/(d^2*vecprod(ord)))));
  my(bins=plus_bins(M,phi,q,r,g),h=bins[2]%3);
  require(bins==[4,-2,-2] && h==1 && h==(-2*Jdisc)%q,"deep analytic comparison");
  print("{\"global_denominator_witness\":true,\"q\":",q,",\"r\":",r,",\"g\":",g,
        ",\"group\":",G,",\"point_multipliers\":",d*ord,",\"height_matrix\":",as_rows(B),
        ",\"corrected_discriminant\":",Jdisc,",\"bins\":",bins,",\"h\":",h,"}");
};

check(E, M, phi, q, r, g, expected_h, control) = {
  my(Er=ellinit(E[1..5],r), P=[[0,0],[1,0]], G=ellgroup(Er));
  my(n=vecprod(G), m=n/q^2, root=Mod(g,r)^((r-1)/q));
  require(isprime(r) && isprime(q) && r!=389 && r!=q,"prime conditions");
  require((r-1)%q==0 && (control || (r-1)%q^2==0),"ray conditions");
  require(znorder(Mod(g,r))==r-1,"not a primitive root");
  require(#G==2 && G[2]%q==0 && valuation(n,q)==2,"local q-primary group");
  my(torsion=vector(2,i,ellmul(Er,P[i],m)));
  require(ellmul(Er,torsion[1],q)==[0] && ellmul(Er,torsion[2],q)==[0],"torsion");
  my(w=if(#torsion[1]==1||#torsion[2]==1,Mod(1,r),ellweilpairing(Er,torsion[1],torsion[2],q)));
  my(z=znlog(w,root,q), B=matrix(2,2), finite_tate=matrix(2,2));
  for(i=1,2,for(j=1,2,
    my(T=torsion[j], f=finite_height(Er,P,P[i],T,q,r));
    my(t=if(#T==1,Mod(1,r),elltatepairing(Er,T,P[i],q)^((r-1)/q)));
    require(t*f==1,"reduced Tate and height function disagree");
    if(control,require(f==global_height(E,P,P[i],P[j],q,m,r),"rational height mismatch"));
    B[i,j]=znlog(f,root,q);
    finite_tate[i,j]=znlog(t,root,q);
  ));
  my(detB=matdet(B)%q, Jdisc=lift(Mod(detB,q)/m), square=lift((Mod(z,q)/m)^2));
  require(Jdisc==square,"corrected geometric discriminant vs Weil square");
  if(control,
    print("{\"control\":true,\"q\":",q,",\"r\":",r,",\"g\":",g,",\"m\":",m,
          ",\"q_m\":",q*m,",\"height_matrix\":",as_rows(B),
          ",\"weil_log\":",z,",\"corrected_discriminant\":",Jdisc,"}");return()
  );
  my(bins=plus_bins(M,phi,q,r,g));
  my(h=sum(j=0,q-1,binomial((-j)%q,2)*bins[j+1])%q);
  require(h==expected_h,"analytic certificate");
  require(h==(-2*Jdisc)%q,"analytic and arithmetic digits disagree");
  print("{\"q\":",q,",\"r\":",r,",\"g\":",g,",\"a_r\":",r+1-n,
        ",\"group\":",G,",\"m\":",m,",\"mP\":",lift(torsion[1]),",\"mQ\":",lift(torsion[2]),
        ",\"root\":",lift(root),",\"weil_value\":",lift(w),",\"weil_log\":",z,
        ",\"tate_matrix\":",as_rows(finite_tate),",\"height_matrix\":",as_rows(B),
        ",\"corrected_discriminant\":",Jdisc,",\"bins\":",bins,",\"h\":",h,"}");
};

run() = {
  my(E=ellinit([0,1,1,-2,0]), M,phi);
  [M,phi]=msfromell(E,1);
  require(E.disc==389 && denominator(phi)==1,"model or plus lattice");
  check(E,M,phi,7,281,3,0,1);
  check(E,M,phi,3,127,3,0,1);
  deeper_ray_control(E,M,phi);
  my(rows=[[3,12421,7,1],[5,116201,3,3],[7,38711,7,6],[7,1655123,2,5],
           [7,8171437,2,6],[7,12559093,2,3],[7,29827183,28,0],[7,27992819,28,5],
           [11,2678941,2,9],[11,4080847,3,9],[13,6016063,3,6],[13,8089693,2,5]]);
  for(i=1,#rows,check(E,M,phi,rows[i][1],rows[i][2],rows[i][3],rows[i][4],0));
};
iferr(run(),e,print("ERROR ",e);quit(1));
quit(0)
