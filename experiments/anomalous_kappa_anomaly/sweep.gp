\\ Season 2, experiment 1. Run from this directory: gp -q -f -s 256M sweep.gp
\\ candidates.txt is trusted local GP input, generated from numeric allgens fields.
\\ Each output line is a CSV record. Matrices are row-major, separated by spaces.
check(ok,msg) = if(!ok, error(msg));

resmod(x,q) = lift(Mod(x,q));
colstr(x) = strjoin(apply(t->Str(t),Vec(x)), " ");
matstr(A) = colstr(vector(#A^2,k,A[1+(k-1)\#A,1+(k-1)%#A]));
unit3(x,p) = resmod(x/p^valuation(x,p),p^3);

\\ Project reduction to the order-p subgroup. Denominators divisible by p give O.
redpt(C,P,p,h) = if(denominator(P[1])%p==0,[0],ellmul(C,Mod(P,p),h));

\\ Columns of S give f_i in the original basis, f_1 a pivot, phi(f_i)=0 for i>1.
adapt(C,B,p,h) = {
  my(r=#B, pts=apply(P->redpt(C,P,p,h),B), j=0, S=matid(r), phi, T, a);
  for(i=1,r,if(pts[i]!=[0], j=i; break));
  if(!j,return([]));
  T=pts[j];
  phi=vector(r,i,if(pts[i]==[0],0,elllog(C,pts[i],T,p)));
  S[,1]=matid(r)[,j]; S[,j]=matid(r)[,1];
  for(i=2,r, a=lift(Mod(phi*S[,i],p)); if(2*a>p,a-=p); S[,i]-=a*S[,1]);
  check(abs(matdet(S))==1 && resmod(phi*S,p)==matid(r)[1,],"adaptation");
  [S,phi,j];
};

\\ Miller function with divisor p[T]-p[O]. Return the coefficient of dt
\\ in dlog at O. The last vertical line contributes -a_1.
dlog0(C,T,p) = {
  my(x=T[1],y=T[2],Q=T,b=-C.a1,s);
  check(ellorder(C,T)==p,"torsion order");
  for(k=1,p-2,
    s=if(k==1,(3*x^2+2*C.a2*x+C.a4-C.a1*y)/(2*y+C.a1*x+C.a3),
              (Q[2]-y)/(Q[1]-x));
    b+=s; Q=elladd(C,Q,T));
  check(Q==ellneg(C,T) && b!=0,"Miller differential");
  b;
};

\\ Determinantal divisors over Z_p for a nonsingular integral matrix of size 2 or 3.
smith(A,adjA,d,p) = {
  my(a=valuation(A,p),b=valuation(adjA,p),t=valuation(d,p));
  if(#A==2,[a,t-a],[a,b-a,t-b]);
};

\\ Evaluate the canonical projection, not a leading-digit approximation.
heights(E,B,p,m,n,S,D,c) = {
  my(r=#B,L=log(1+p+O(p^n)),H=ellpadicheightmatrix(E,p,n,B),s=ellpadics2(E,p,n));
  my(z=vector(r,i,ellpadiclog(E,p,n,ellmul(E,B[i],m))/m)~,G=(H[1]-s*H[2])/L);
  my(R=matdet(G),K=z~*matadjoint(G)*z,R0=ellpadicregulator(E,p,n,B)/L^r);
  my(A=D*S~*G*S*D,w=D*S~*z/p,d=matdet(A),J=matadjoint(A),t=valuation(d,p));
  my(a=valuation(R,p),b=valuation(K,p),sn,chi,delta=1+p,shift);
  check(valuation(H[2]+z*z~,p)>=6,"log tensor");
  check(min(valuation(A,p),valuation(w,p))>=0,"nonintegral adapted data");
  check(vecmin([padicprec(A,p),padicprec(w,p),padicprec(J,p)])>=max(3,t+1),"matrix precision");
  check(R!=0 && K!=0 && d!=0 && vecmin([padicprec(R,p)-a,padicprec(K,p)-b,padicprec(R0,p)-a])>=3,"unresolved valuation or unit");
  check(valuation(R-R0,p)>=a+3 && valuation(d-p^2*R,p)>=t+3,"regulator");
  check(valuation(w~*J*w-K,p)>=b+3,"adapted kappa");
  check(t==a+2 && padicprec(d,p)>=t+3,"det precision");
  shift=matdet((H[1]-(s-delta/12)*H[2])/L)-R;
  check(valuation(shift+delta*K/(12*L),p)>=b+2,"splitting change");
  sn=smith(A,J,d,p);
  check(vecsort(sn)==sn && sn[1]>=0 && vecsum(sn)==t,"Smith exponents");
  chi=2*w[1]/c-A[1,1]/c^2;
  check(valuation(A[,1]-c*w,p)>=1,"first column");
  check(valuation(K-d*chi,p)>=2+valuation(J,p),"refined congruence");
  check((b>0)==(t>0 || valuation(w[1],p)>0),"vanishing criterion");
  check(valuation(p^2*G,p)>=0,"integrality");
  [a,b,unit3(R,p),unit3(K,p),resmod(p^2*G,p),resmod(z,p),resmod(A,p^2),
   resmod(w,p^2),resmod(J,p),sn,resmod(chi,p^2),resmod(d,p^2)];
};

runrow(row) = {
  my(label,N,aa,B,p,m,E,C,gd,r,h,ab,S,phi,j,D,c,M,Y,Z,A,J,P2,w,rs,ra,rg,split);
  [label,N,aa,B,p,m]=row;
  E=ellinit(aa); C=ellinit(aa,p); gd=ellglobalred(E); r=#B; h=m/p;
  check(gd[1]==N && N%p && ellcard(C)==m && m%p==0 && h%p,"curve data");
  check(ellminimalmodel(E).disc==E.disc && vecmin(ellisoncurve(E,B)),"model or points");
  \\ The original RC-2 basis on 5077a1 differs by an integral determinant-one change.
  if(label=="5077a1" && p==5,
    check([ellsub(E,B[2],B[1]),ellneg(E,elladd(E,B[2],B[3])),B[3]]==[[-2,3],[-1,3],[0,2]],
          "RC-2 basis"));
  ab=adapt(C,B,p,h);
  if(gd[3]%p==0 || !#ab,
    print("SKIP,",label,",",r,",",p,",",m,",",gd[3],",",if(!#ab,"zero_index_exponent","tamagawa"));return());
  [S,phi,j]=ab; D=matid(r); D[1,1]=p;
  M=h; for(i=1,#gd[5],M=lcm(M,gd[5][i][4]));
  c=lift(-dlog0(C,ellneg(C,redpt(C,B[j],p,M)),p)/M);
  Y=heights(E,B,p,m,14,S,D,c); Z=heights(E,B,p,m,22,S,D,c);
  check(Y==Z,"precision replay");
  P2=Y[5]; A=Y[7]; w=Y[8]; J=Y[9];
  rs=matrank(Mod(A,p)); ra=matrank(Mod(J,p)); rg=matrank(Mod(P2,p));
  split=(w[1]%p==0);
  check(P2==resmod(A[1,1]*phi~*phi,p) && rg==1-split,"leading matrix");
  check(ra==if(rs==r,r,rs==r-1) && rs==sum(i=1,r,Y[10][i]==0),"residual ranks");
  check(rs==r || resmod(J*w,p)==Col(vector(r)),"radical");
  print("ROW,",label,",",N,",",r,",",p,",",m,",",gd[3],",",M,",",Y[1],",",Y[2],",",
    Y[3],",",Y[4],",",rg,",",rs,",",ra,",",split,",",c,",",colstr(Y[10]),",",
    colstr(phi),",",matstr(S),",",colstr(Y[6]),",",matstr(P2),",",matstr(A),",",
    colstr(w),",",matstr(J),",",Y[12],",",Y[11],",",E.c6);
};

{
  rows=concat(readvec("candidates.txt"),readvec("holdout.txt"));
  for(i=1,#rows, iferr(runrow(rows[i]),err,print("FAIL ",rows[i][1]," ",rows[i][5]," ",err);quit(1)));
  print("DONE ",#rows);
}
quit;
