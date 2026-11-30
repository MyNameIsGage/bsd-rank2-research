\\ Run with gp -fq check.gp. Good ordinary rank-two rows at 2.
default(parisizemax,768000000)

check(ok,message)=if(!ok,error(message));

symbol(M,phi,z)=mseval(M,phi,[oo,z]);
coefficient_receipt(E,expected)={
  my(M,phi,N=ellglobalred(E)[1],n=12,m=2^n,jcount=m/4,d,A=0,B=0);
  my(g=Mod(1,m),entry,w,a,u,c,mom,cross,coverage=vector(m));
  [M,phi]=msfromell(E,1);
  check(isprime(N)&&E.disc<0&&ellrootno(E)==1,"period, level and sign");
  check(symbol(M,phi,0)==0,"nonzero modular symbol at zero");
  \\ I and the matrices [0,-1;1,j] give the N+1 cosets at prime level.
  d=denominator(concat([symbol(M,phi,0)],vector(N,j,mseval(M,phi,[0,if(j==1,oo,-1/(j-1))]))));
  check(d==2,"Manin-symbol denominator");
  u=select(z->valuation(z,2)==0,polrootspadic('x^2-ellap(E,2)*'x+2,2,20))[1];
  for(j=0,jcount-1,
    w=binomial(j,2);
    forstep(signval=-1,1,2,
      a=lift(signval*g);
      check(a%2 && !coverage[a],"duplicate class");
      coverage[a]=1;
      A+=w*symbol(M,phi,a/m);
      B+=w*symbol(M,phi,a/(m/2));
    );
    g*=5;
  );
  check(g==1 && vecsum(coverage)==m/2,"unit enumeration");
  c=A/u^n-B/u^(n+1);
  check(padicprec(c,2)>=8 && lift(c)%256==expected,"classical sum");
  mom=mspadicmoments(mspadicinit(M,2,20),phi);
  cross=polcoef(mspadicseries(mom),2);
  check(padicprec(cross,2)>=8 && lift(cross)%256==expected,"overconvergent check");
  print("classical depth=",n," Manin denominator=",d," alpha mod 2^20=",lift(u)%2^20," A=",A," B=",B," c2 mod 256=",expected,"; overconvergent c2=",cross);
};

row(N,model,points,v,digit,expected)={
  my(E=ellinit(model),des,forms,t,H,G,D,c,b,q,prec,checks=[15,22],tested);
  check(ellglobalred(E)[1]==N && E.disc==-N && ellap(E,2)==-1,"curve");
  check(elltors(E)[1]==1 && ellisoncurve(E,points[1]) && ellisoncurve(E,points[2]),"points or torsion");
  tested=[points[1],points[2],elladd(E,points[1],points[2])];
  check(vector(3,i,ellisdivisible(E,tested[i],2))==[0,0,0],"2-saturation");
  des=ellrank(E,0,points); forms=ell2cover(E);
  check(des[1..3]==[2,2,0] && #forms==2,"rank or Selmer dimension");
  print("N=",N," model=",model," generators=",points," a2=-1 #E(F2)=4 torsion=1 2-Selmer dimension=",#forms," rank record=",des[1..3]);
  for(i=1,#checks,
    prec=checks[i]; [H,G]=ellpadicheightmatrix(E,2,prec,points);
    D=matdet(H-'s*G); c=polcoef(D,0); b=polcoef(D,1); q=polcoef(D,2);
    check(padicprec(c,2)>v && valuation(c,2)==v,"constant determinant term");
    check(padicprec(b,2)>digit && valuation(b,2)==digit,"linear determinant term");
    check(padicprec(q,2)>v && valuation(q,2)>v,"quadratic determinant term");
    print("height input precision=",prec," determinant [constant,linear,quadratic]=", [c,b,q]);
  );
  print("raw regulator valuation=",v," log(5)-normalized valuation=",v-4);
  coefficient_receipt(E,expected);
};
run()={
  setrand(1);
  print("PARI/GP ",version()," ordinary p=2, trivial sign-character, gamma=5, full real Neron period");
  row(433,[1,0,0,0,1],[[0,1],[-1,1]],0,5,199);
  row(563,[1,1,1,-15,16],[[2,-2],[4,4]],1,3,150);
  row(643,[1,0,0,-4,3],[[1,0],[2,1]],2,5,116);
  print("PASS");
};
iferr(run(),err,print("ERROR ",err);quit(1))
quit(0)
