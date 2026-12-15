\\ PARI/GP 2.19.1. Good ordinary odd p, prime level N in this prototype.
\\ The first functions use dynamic context supplied by run_case in check.gp.
guard(ok,msg)=if(!ok,error(msg));
res(x,m)=lift(Mod(x,m));
digit(x,p,k)={
  guard(padicprec(x,p)>=k && valuation(x,p)>=0,"insufficient absolute precision");
  res(x,p^k);
};
logcoord(b,k)=digit(log(b+O(p^(k+3)))/L,p,k);
cusp(a,b)=if(b==0,oo,a/b);
shifted(x,t)=if(x==oo,oo,(x+t)/p);
scaled(x)=if(x==oo,oo,p*x);
rep(i)=if(i==N+1,matid(2),[0,-1;1,i-1]);

\\ One reusable first-moment table per level and prime. Index i is 1-based.
make_row(i)={
  my(v=rep(i),x=cusp(v[1,1],v[2,1]),y=cusp(v[1,2],v[2,2]));
  my(s=mseval(M,phi,[x,y]),inf=mseval(M,phi,[scaled(x),scaled(y)]));
  my(B=vector(p,j,mseval(M,phi,[shifted(x,j-1),shifted(y,j-1)])));
  my(U=vecsum(B)+inf,J=sum(j=1,p,(j-1)*B[j]),H);
  guard(U==ap*s && denominator(concat(B,[s,inf]))%p,"row trace or denominator");
  H=vector(p,k,res(sum(j=1,p,if(j==k,0,B[j]/(j-k))),p));
  [s,res(U,p),res(J,p),res(inf,p),apply(x->res(x,p),B),H];
};

\\ Farey path from infinity to a/m. Return the exact symbol and the
\\ first moment of its p translates mod p, without traversing those translates.
\\ Columns are (previous convergent, current convergent), oriented to det +1.
path_row(a,m)={
  my(x=0,y=1,z=1,w=0,sgn=1,u,v,i,A,B,C,D,k,R,s=0,h=0,g);
  while(m,
    k=a\m; [a,m]=[m,a%m];
    u=x+k*z; v=y+k*w;
    g=[sgn*z,u;sgn*w,v];
    i=if(w%N,res(v/(sgn*w),N)+1,N+1);
    R=rows[i]; s+=R[1];
    g=g*rep(i)^(-1);
    guard(g[2,1]%N==0 && matdet(g)==1,"coset");
    A=g[1,1]%p; B=g[1,2]%p; C=g[2,1]%p; D=g[2,2]%p;
    if(C==0,
      h+=res((A*R[3]-B*(R[2]-R[4]))/D,p),
      k=res(D/C,p)+1;
      h-=res(A*(R[2]-R[5][k])/C+R[6][k]/C^2,p));
    [x,y,z,w]=[z,w,u,v]; sgn=-sgn);
  [s,h%p];
};

\\ Take a nonnegative equivalent cusp for negative centered representatives.
packet(b,centered,{correctlift=1},{d=2})={
  my(m=p^d,n=m*p,a,k0,s1=path_row(b%(m/p),m/p)[1],s2=path_row(b%m,m)[1],s3,h,t);
  my(A=0,B=0,D=0,total=0,off=if(centered,(p-1)/2,0),T1,T2);
  for(k=0,p-1,
    t=k-off;
    a=b+m*t; k0=(a-a%n)/n;
    [s3,h]=path_row(a%n,n);
    \\ Moving a lift by k0*p^(d+1) reindexes its p children.
    if(correctlift,h=res(h-k0*(ap*s3-s2),p));
    total+=s3; A+=t*s3; B+=t^2*s3; D+=h);
  guard(total==ap*s2-s1,"parent trace");
  T1=sum(k=0,p-1,k-off); T2=sum(k=0,p-1,(k-off)^2);
  \\ The entries already include Taylor-increment factors, but no F or c_inf.
  [logcoord(b,d+1),res(ia^d*s2-ia^(d+1)*s1,q),
   res(p*unitL*ia^(d+1)*A/b,q),res(-p*unitL*ia^(d+2)*s2*T1/b,q),
   res(p^2*ia^(d+2)*D/b,q),res(p^2*ia^(d+1)*B/b^2,q),res(-p^2*ia^(d+2)*s2*T2/b^2,q)];
};

\\ Simultaneous normalized falling factorial and its first two Hasse derivatives.
\\ Rows of output are contributions of the six terms in packet, degrees 0..p-1.
terms(P)={
  my(y=P[1],f=1,d=0,e=0,out=matrix(6,p),j);
  for(i=1,p,
    out[,i]=[f*P[2],d*P[3],d*P[4],d*P[5],e*P[6],e*P[7]]~%q;
    if(i<p,j=y-i+1;
      [f,d,e]=apply(x->res(x/i,q),[j*f,j*d+f,j*e+d])));
  out;
};
combine(T)=vector(p,j,res(vecsum(T[,j])/ci,q));

\\ Production path. Only positive half-parents. No depth-four cusp loop.
reduced()={
  my(total=matrix(6,p),half=vector(p^2\2),P,T);
  for(b=1,#half,if(b%p,
    P=packet(b,0); T=terms(P);
    half[b]=[P,combine(T)]; total+=T));
  [combine(2*total),half,matrix(6,p,i,j,res(2*total[i,j]/ci,q))];
};

\\ For any degree use d=2+floor(log_p r) and d+1 digits in P[1].
\\ Divide AFTER the exact falling-factorial recurrence and the scaling.
shifted_value(P,r,d)={
  my(y=P[1],a=1,b=0,c=0,h=p^(d-2));
  for(j=0,r-1,[a,b,c]=[(y-j)*a,(y-j)*b+a,(y-j)*c+b]);
  res((a*P[2]+h*b*(P[3]+P[4]+P[5])+h^2*c*(P[6]+P[7]))/(ci*r!),q);
};
