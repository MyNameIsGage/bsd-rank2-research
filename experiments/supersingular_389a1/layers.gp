\\ Run with gp -fq -s 128M layers.gp. All paths point from infinity to x.
default(realprecision,60);
must(test,msg) = if(!test,error(msg));
s(W,x) = mseval(W[1],W[2],[oo,x]);
\\ Phi_(p^m)(1+T) through degree 2 by its geometric sum
fac(p,m) = sum(r=0,p-1, (1+'T+O('T^3))^(r*p^(m-1)));
coeffs(F) = vector(3,i,polcoef(F,i-1,'T));
red(F,q) = lift(Mod(coeffs(F),q));
\\ The Teichmuller lift of each residue heads a cyclic walk, no discrete log.
direct(W,p,n) = {
  my(t=getwalltime(), h=p^n, d=h*p, H=vector(h),a,S,Q=1+O('T^3),A);
  for(r=1,p-1,
    a=lift(Mod(r,d)^h);
    for(j=1,h,H[j]+=s(W,a/d);a=a*(1+p)%d)
  );
  S=vector(3,k,sum(j=1,h,H[j]*binomial(j-1,k-1)));
  print("n=",n," d=",d," units=",h*(p-1)," moments=",S," direct_ms=",getwalltime()-t);
  if(n==0,return(S[1]));
  forstep(i=if(n%2,2,1),n,2,Q*=fac(p,i));
  A=(-1)^(1+n\2)*Ser(S,'T)/Q;
  print("   signed ",if(n%2,"+","-")," connected mod ",p^((n+1)\2)," = ",red(A,p^((n+1)\2)));
  A
};
control(model,p,N) = {
  my(E=ellinit(model),W=msfromell(E,1),z=s(W,0),t,r,S,F,D,H,A,B,U);
  must(ellglobalred(E)[1]==N && ellap(E,p)==0 && z!=0,"rank zero setup");
  must(abs(lfun(E,1)/E.omega[1]-z)<1e-45,"nonzero period scale");
  print("control model=",model," N=",N," p=",p," c_inf=",1+(E.disc>0)," s(0)=",z);
  D=vector(4,n,direct(W,p,n));
  must(polcoef(D[1],0)==(p-1)*z && polcoef(D[2],0)==2*z,"constant signs");
  t=getwalltime();
  U=mspadicinit(W[1],p,7,1);
  S=mspadicseries(mspadicmoments(U,W[2]));
  print("   OMS init+moments+series_ms=",getwalltime()-t);
  for(i=1,2,
    F=sum(k=0,2,polcoef(S[i],k)*'T^k)+O('T^3);
    H=1+O('T^3);
    forstep(m=3-i,6,2,H*=fac(p,m)/p);
    B=(-1)^(i-1)*p*F/H;
    A=D[i+2];
    must(polcoef(A,0)==polcoef(D[i],0) && red(A,p)==red(D[i],p),"layer compatibility");
    for(k=0,2,must(padicprec(polcoef(B,k),p)>=2 && valuation(polcoef(A-B,k),p)>=2,"OMS dictionary"));
    print("   component ",i," raw=",F," signed mod p^2=",red(truncate(lift(B)),p^2)," PASS")
  );
};
facts(E,W,p,N,tw) = {
  my(G=ellglobalred(E),rk=ellrank(E),C=1+(E.disc>0),chi,L,tbl,bad,den);
  must(G[1]==N && isprime(N) && ellap(E,p)==0 && ellrootno(E)==1 && rk[1]==2 && rk[2]==2 && s(W,0)==0,"rank two setup");
  print("N=",N," p=",p," a_p=",ellap(E,p)," rank=",rk," sign=",ellrootno(E)," s(0)=",s(W,0));
  print("disc=",E.disc," c_inf=",C," Tam=",G[3]," torsion=",elltors(E)[1]," v_N(j)=",valuation(E.j,N)," isogeny class size=",#ellisomat(E)[1]);
  if(N==389,
    must(E.disc==389 && G[3]==1 && elltors(E)[1]==1 && #ellisomat(E)[1]==1,"curve invariants");
    bad=select(q->ellap(E,q)==0,primes([5,p]));
    print("supersingular [5,107]=",bad);
    must(bad==[107],"smallest prime");
    forprime(q=2,100,
      if(kronecker(ellap(E,q)^2-4*q,p)==-1,
        print("irreducible Frobenius q=",q," a_q=",ellap(E,q)," disc=",ellap(E,q)^2-4*q," Legendre=-1");break))
  );
  if(tw,
    chi=sum(a=1,tw,kronecker(tw,a)*s(W,a/tw));
    L=sqrt(tw)*lfun(ellinit(elltwist(E,tw)),1);
    must(chi && abs(chi-L/E.omega[1])<1e-45,"twist calibration");
    print("D=",tw," sum=",chi," sqrt(D)L(E_D,1)/Omega0=",L/E.omega[1]," ratio to full=",chi*ellbsd(E)*elltors(E)[1]^2/G[3]/L)
  );
  \\ Representative [0,-1;1,y] for (1:y), and I for (0:1).
  tbl=concat(vector(N,i,mseval(W[1],W[2],[0,if(i==1,oo,-1/(i-1))])),[s(W,0)]);
  den=denominator(tbl);
  print("Manin count=",#tbl," denom=",den," phi denom=",denominator(W[2])," min,max=",[vecmin(tbl),vecmax(tbl)]);
  must(den==1 && denominator(W[2])==1,"integrality");
  print("TABLE ",N," ",tbl)
};
ranktwo(model,p,N,tw,depth) = {
  my(E=ellinit(model),W=msfromell(E,1),A);
  facts(E,W,p,N,tw);
  must(direct(W,p,0)==0,"level p");
  for(n=1,depth,
    A=direct(W,p,n);
    must(polcoef(A,0)==0 && valuation(polcoef(A,1),p)>=(n+1)\2,"low terms"))
};
{
print("PARI ",version());
control([0,0,0,-1,0],7,32);
control([0,-1,1,-10,-20],19,11);
ranktwo([0,1,1,-3,0],5,1613,0,4);
ranktwo([0,1,1,-2,0],107,389,5,2);
print("PASS all GP layers");
}
quit
