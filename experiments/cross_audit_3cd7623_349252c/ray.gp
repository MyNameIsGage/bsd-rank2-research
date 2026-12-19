\\ Positive logs refer to 1+p.  Ideals are evaluated on generators.
raylog(a,p)=if(a%p,(1-lift(Mod(a,p^2)^(p-1)))/p%p,-1);
root(d,p)=lift((1+sqrt(-d+O(p^2)))/2)%p^2;
\\ Write a_rs as sum over n=m^2 N(a+b*w), with the bad primes omitted from m.
coeffs(E,d,p,B)={
  my(w=root(d,p),L=vector(p^2,i,raylog(i,p)),A=ellan(E,B),C=vector(p,i,vectorsmall(B)),e,h,z,j,n);
  for(b=0,sqrtint(4*B\d),
    h=sqrtint(4*B-d*b^2);
    for(a=if(b,ceil((-b-h)/2),1),(h-b)\2,
      e=L[(a+b*w-1)%p^2+1]; if(e<0,next);
      n=a^2+a*b+(1+d)/4*b^2; z=A[n];if(!z,next);
      C[e+1][n]+=z;
    )
  );
  \\ Descending n ensures that square multiples never feed back.
  forstep(n=B\4,1,-1,
    for(i=1,p, z=C[i][n]; if(!z,next);
      for(m=2,sqrtint(B\n), if(gcd(m,571*d*p)>1,next);
        j=(i-1+L[(m-1)%p^2+1])%p+1;
        C[j][m^2*n]+=z*m*kronecker(-d,m)
      )
    )
  );
  C
}
\\ V(y)=y K_1(y), V'=-y K_0(y), n V_nn = c^2 V/4 at y=c sqrt(n).
\\ Taylor polynomial with independent variable n-midpoint.
kernel(c,h,N)={
  my(y=c*sqrt(h),v=vector(N+1));
  v[1]=y*besselk(1,y); v[2]=-c^2/2*besselk(0,y);
  for(j=0,N-2,
    v[j+3]=(-j*(j+1)*v[j+2]+c^2/4*v[j+1])/(h*(j+2)*(j+1))
  );
  Polrev(v)
}
moments(C,c,N)={
  my(B=#C[1],p=#C,S=vector(p),U=S,D=S,lo=1,hi,h,V,K,t,a,b);
  while(lo<=B,
    hi=min(B,lo+lo\9); h=(lo+hi)\2;
    V=kernel(c,h,N); K=-2*deriv(V)/c^2;
    for(n=lo,hi,
      t=0; for(i=1,p,if(C[i][n],
        if(!t,a=subst(V,x,n-h)/n;b=subst(K,x,n-h);t=1);
        S[i]+=a*C[i][n]; U[i]+=b*C[i][n]; D[i]+=2*b/n*C[i][n]
      ))
    );lo=hi+1
  );
  [Polrev(S),Polrev(U),Polrev(D)]
}
runray(d,p,B,N,scale=1)={
  my(E=ellinit([0,1,1,-4,2]),T=ellminimalmodel(elltwist(E,-d)),F=571*d*p^2,w=root(d,p),L=vector(p^2,i,raylog(i,p)),barchi=-1);
  for(a=-p,p,for(b=-p,p,if(a^2+a*b+(d+1)/4*b^2==p && (a+b*w)%p,barchi=raylog(a+b*w,p))));
  print("d,p,w,chi(barP),chi(571),chi(d),sqrtN,bits,B,N,scale=", [d,p,w,barchi,raylog(571,p),raylog(d,p),F,default(realbitprecision),B,N,scale]);
  my(C=coeffs(E,d,p,B),c=4*Pi/sqrt(F),unit=if(d==3,3,1),J=moments(C,c*sqrt(scale),N)/unit,H=if(scale==1,J,moments(C,c/sqrt(scale),N)/unit));
  my(Z=exp(2*Pi*I/p^2),z=Z^p,period=E.omega[1]*T.omega[1]);
  for(k=1,p-1,
    my(r=z^k,tau=sum(a=1,p^2,if(L[a]>=0,r^L[a]*Z^a)),ep= -r^(raylog(571,p)+raylog(d,p)-4*barchi)*(tau/p)^2);
    my(u=subst(J[2],x,r),v=conj(subst(H[2],x,r))/scale^2,obs=u/v);
    my(value=subst(J[1],x,r)+ep*conj(subst(H[1],x,r)),A=conj(tau)*value/period);
    print("k,epsilon,observed,diff=", [k,ep,obs,abs(ep-obs)]);
    my(der=subst(J[3],x,r)-ep*conj(subst(H[3],x,r))+(log(scale*4*Pi^2/F)+2*Euler)*value);
    print("local[complex,571-pair,d,P,Pbar],w(E),w(twist)=",[-1,r^raylog(571,p),r^raylog(d,p),r^(-4*barchi)*(tau/p)^2,1,ellrootno(E),ellrootno(T)]);
    print("L,A=", [value,A]);print("derivative=",der);
    if(abs(A)>10^-10,
      my(W=concat(vector(p-1,i,r^(i-1)),[A]),R=lindep(W,15));
      print("relation,residual=", [R,abs(W*R)]);if(abs(R[p])!=1 || abs(W*R)>10^-15,error("recognition"))
    )
  )
}
