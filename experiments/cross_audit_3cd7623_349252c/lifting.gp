read("tame.gp");
print("printed 681b1 equation N=",ellglobalred(ellinit([1,1,1,-1154,-15345]))[1]);
\\ ord_I through membership modulo Y^k. Finite bound follows from I^m subset qI.
ordI(v,m,D)={
  if(v%D==vector(m),return("inf"));
  for(k=1,2*m,
    my(M=matrix(k,k,i,j,if(i>j,binomial(m,i-j))),b=vector(k,i,if(i<=m,v[i]%D))~);
    if(type(matsolvemod(M,D,b))=="t_INT",return(k-1))
  );error("bound")
}
raw(v,D)={
  for(i=1,#v,if(v[i]%D,return(i-1)));"inf"
}
scalars(v,u,D)=select(i->gcd(i,D)==1 && (v-i*u)%D==vector(#v),[1..D]);
audit(q,a,b,V,lambda,n)={
  my(E=ellinit(a),F=ellinit(b),N=ellglobalred(E)[1],T=tors(F),C=classes(F,V,T),M,f,U,g);
  [M,f]=msfromell(E,1);[U,g]=msfromell(F,1);
  my(m=q^2,z=mseval(M,f,[oo,0]),w=mseval(U,g,[oo,0]));
  print("N,q,denominators,connected constants,a3=", [N,q,denominator(f),denominator(g),z,w,ellap(E,3),ellap(F,3)]);
  print("dimension,exceptions mod q,exceptions by lift=", [#f,hammingweight((2*f-2*lambda*g)%q),vector(q,i,hammingweight((2*f-2*(lambda+q*(i-1))*g)%m))]);
  if((f-lambda*g)%q!=vector(#f)~,error("symbol congruence"));
  my(P=select(r->r%m==1 && N%r,primes([2,4000]))[1..n],Q=select(r->r%q==1 && r%m!=1 && N%r,primes([2,4000]))[1..20]);
  for(pass=1,2,my(R=if(pass==1,P,Q),h=if(pass==1,m,q));
    print("N r h trace c0modq3 order(q) raw(q2) orderI(q2) unitScalars(q2) firstCoeffs_A_B(q2) [K,J,index,basis,H,bare,pred,obs,ratio,match]");
    for(i=1,#R,
      my(r=R[i],A=tay(mtpoly(M,f,r,h)),B=tay(mtpoly(U,g,r,h)),l=ellap(E,r),D=znlog(Mod(N,r),znprimroot(r))%h);
      if(A[1]!=(l-2)*z || B[1]!=0 || (A-lambda*B)%q!=vector(h),error("augmentation or projection"));
      if((2*A[2]-D*A[1])%h || 2*B[2]%h,error("linear FE"));
      my(J=if(pass==1,check(F,V,T,C,r,h,B[3]%h),[]),orders=apply(v->ordI(v,h,m),[A,B]));
      print(N," ",r," ",h," ",l," ",A[1]%q^3," ",[raw(A,q),raw(B,q)]," ",[raw(A,m),raw(B,m)]," ",orders," ",scalars(A,B,m)," ",[A[1..min(7,h)]%m,B[1..min(7,h)]%m]," ",J)
    )
  )
}
audit(5,[1,-1,0,-332311,-73733731],[1,0,1,0,2],[[-1,1],[1,1]],2,20);
audit(3,[1,1,0,-1154,-15345],[0,-1,1,0,2],[[0,1],[3,4]],1,12);
