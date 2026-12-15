\\ Independent paths for the coefficient, raw moments, and BSD comparison.
default(realprecision,60);
read("integrator.gp");

\\ Full depth four. Enumerate log coordinates using Teichmueller representatives.
\\ No continued fractions, logarithms or cached Hecke rows from the integrator.
direct()={
  my(m=p^4,omega=vector(p-1,j,lift(Mod(j,m)^q)),g=Mod(1,m),x,y,B);
  my(seen=vector(m),s4,s3,mass,tot=vector(p),idx);
  my(byparent=vector(p^2,i,vector(p)),bychild=vector(q),S=vector(q),w);
  my(root=select(t->valuation(t,p)==0,polrootspadic('X^2-ap*'X+p,p,8))[1]);
  my(ii=digit(1/root,p,3));
  guard(ii==ia,"independent unit root");
  for(y=0,q-1,
    B=vector(p,j,binomial(y,j-1)%q);
    for(a=1,p-1,
      x=lift(g*omega[a]); idx=x%q;
      guard(x%p && !seen[x],"log permutation"); seen[x]=1;
      s4=mseval(M,phi,[oo,x/m]);
      s3=mseval(M,phi,[oo,idx/q]);
      S[idx]=s3;
      bychild[idx]+=s4*(x\q);
      mass=res((ii^4*s4-ii^5*s3)/ci,q);
      w=mass*B;
      byparent[x%p^2]+=w; tot+=w);
    g*=1+p);
  guard(vecsum(seen)==(p-1)*q,"depth-four coverage");
  [tot%q,apply(x->x%q,byparent),S,bychild];
};

\\ Unpaired depth three. Compute the connected moments of powers directly,
\\ using the one-step formula. This path has no F_r or depth-two Taylor terms.
raw_moments(S,W)={
  my(s,h,y,m0,m1,R=vector(p^2,i,vector(p)),b);
  for(a=1,q-1,if(a%p,
    [s,h]=path_row(a,q);
    guard(s==S[a] && h==res(W[a],p),"first row moment at depth three");
    y=logcoord(a,3);
    m0=res(ia^3*s-ia^4*mseval(M,phi,[oo,(a%p^2)/p^2]),q);
    m1=res(p^2*ia^4*h/a,q);
    b=a%p^2; R[b][1]+=m0;
    for(j=1,p-1,R[b][j+1]+=m0*y^j+m1*j*y^(j-1))));
  apply(x->x%q,R);
};

\\ Verify each parent using both choices of digits and a shifted lift.
check_parents(H,directparents,rawparents)={
  my(change=matrix(p,p,i,j,if(j>i,0,ci*stirling(i-1,j-1,2)*(j-1)!)));
  my(bad=0,miss=0,nocarry,T,U,b0,C,matches=0,old=0,centered=matrix(6,p),rowlist=List(),P);
  for(b=1,p^2-1,if(b%p,
    b0=min(b,p^2-b);
    guard(H[b0][2]==directparents[b],"paired parent versus direct");
    P=packet(b,1); T=terms(P); C=combine(T);
    guard(C==directparents[b],"centered parent");
    guard(Vec(change*C~)%q==rawparents[b],"raw parent");
    guard(P[4]==0 && (p==3 || P[7]==0),"centered old term");
    if(P[7],old++);
    if(b==b0,centered+=T;
      nocarry=combine(terms(packet(b,1,0)))[3];
      bad+=2*nocarry; if(nocarry!=C[3],miss++);
      listput(rowlist,[b,H[b][1],H[b][2],P,rawparents[b]]));
    U=combine(terms(packet(b+p^2,0)));
    guard(U==C,"shifted lift"); matches++));
  [matches,old,vector(6,i,res(2*centered[i,3]/ci,q)),Vec(rowlist),bad%q,miss];
};

bsd_check(E,basis,n,sha,tam,tor)={
  my(z=log(1+p+O(p^n)),H=ellpadicheightmatrix(E,p,n,basis));
  my(D=matdet((H[1]-ellpadics2(E,p,n)*H[2])/z));
  my(R=ellpadicregulator(E,p,n,basis)/z^2,v=valuation(R,p));
  my(a=select(t->valuation(t,p)==0,polrootspadic('X^2-ap*'X+p,p,n))[1]);
  my(eps=(1-1/a)^2,w=valuation(eps,p),target=tam*sha*eps*R/tor^2);
  guard(R!=0 && valuation(D-R,p)>=v+3,"projected height determinant");
  [digit(a,p,3),v,digit(R/p^v,p,3),w,digit(eps/p^w,p,3),
   digit(eps,p,3),digit(target,p,3)];
};

run_case(model,basis,prime)={
  my(E=ellinit(model),red=ellglobalred(E),ar,rb,tor,reg,sha,ratio);
  local(N=red[1],p=prime,ci=if(E.disc>0,2,1),M,phi,ap,q,L,ia,unitL,rows);
  my(stamp,times=List(),reps=20,out,full,raw,byparent,checks,bsd,den);
  ap=ellap(E,p); q=p^3; L=log(1+p+O(p^10));
  guard(isprime(N) && isprime(p) && p>2 && N%p && ap%p,"level or prime");
  guard(ellminimalmodel(E).disc==E.disc && vecmin(ellisoncurve(E,basis)),"model or points");
  \\ Fixed point of a -> ap-p/a gains a digit at each step.
  ia=res(1/ap,q); for(k=1,2,ia=res(1/(ap-p*ia),q));
  guard((1-ap*ia+p*ia^2)%q==0,"ordinary root");
  unitL=digit(p/L,p,2);
  stamp=getwalltime(); [M,phi]=msfromell(E,1); listput(times,getwalltime()-stamp);
  guard(mseval(M,phi,[oo,0])==0,"central symbol");
  stamp=getwalltime(); rows=vector(N+1,i,make_row(i)); listput(times,getwalltime()-stamp);
  den=denominator(vector(N+1,i,rows[i][1]));
  out=reduced();
  stamp=getwalltime();
  for(k=1,reps,guard(reduced()[1]==out[1],"repeat"));
  listput(times,getwalltime()-stamp);
  stamp=getwalltime(); full=direct(); listput(times,getwalltime()-stamp);
  stamp=getwalltime(); byparent=raw_moments(full[3],full[4]); raw=vecsum(byparent)%q;
  listput(times,getwalltime()-stamp);
  stamp=getwalltime(); checks=check_parents(out[2],full[2],byparent); listput(times,getwalltime()-stamp);
  stamp=getwalltime();
  guard(out[1]==full[1],"full integral");
  guard(raw[1]==0 && raw[2]==0 && out[1][1]==0 && out[1][2]==0,"lower terms");
  guard(res((raw[3]-raw[2])/(2*ci),q)==out[1][3],"raw c2");
  rb=ellrank(E,0,basis); tor=elltors(E)[1];
  guard(rb[1]==2 && rb[2]==2 && tor==1 && ellsaturation(E,basis,14)==basis,"rank or saturation");
  ar=ellanalyticrank(E); reg=matdet(ellheightmatrix(E,basis));
  ratio=ar[2]/(2*ellbsd(E)*reg); sha=round(ratio);
  guard(ar[1]==2 && sha>0 && issquare(sha) && abs(ratio-sha)<10^-35,"analytic quotient");
  bsd=bsd_check(E,basis,14,sha,red[3],tor);
  guard(bsd==bsd_check(E,basis,10,sha,red[3],tor),"BSD precision");
  guard(out[1][3]==bsd[7],"BSD prediction"); listput(times,getwalltime()-stamp);
  print("version ",version());
  print("curve ",[N,E.disc,ci,red[3],tor,rb[1],rb[2],ar[1],sha,den]);
  print("arch ",[ar[2],reg,ratio]);
  print("ordinary ",[p,ap,ia,unitL]);
  print("reduced ",out[1]); print("direct ",full[1]); print("raw ",raw);
  print("parts ",Vec(out[3][,3])); print("centered ",checks[3]);
  print("checked ",[N+1,checks[1],checks[2],(p-1)*p^2,(p-1)*q]);
  print("bsd ",bsd);
  print("packets ",checks[4]);
  print("nocarry ",[checks[5],checks[6]]);
  print("times ",concat(Vec(times),[reps]));
  if(p<=5 && (N==389 || N==709),shifted_test());
  print("DONE");
};

\\ Higher coefficients on the actual curves, d=3, degrees p and p+1.
shifted_test()={
  my(m=p^5,omega=vector(p-1,j,lift(Mod(j,m)^(p^4))),g=Mod(1,m),x,w,P,v);
  my(direct5=vector(q,i,[0,0]),naive=[0,0],total=[0,0]);
  for(y=0,p^4-1,
    for(i=1,p-1,
      x=lift(g*omega[i]);
      w=res((ia^5*mseval(M,phi,[oo,x/m])-ia^6*mseval(M,phi,[oo,(x%p^4)/p^4]))/ci,q);
      direct5[x%q]+=w*[binomial(y,p),binomial(y,p+1)];
      naive+=w*[binomial(y%q,p),binomial(y%q,p+1)]);
    g*=1+p);
  for(b=1,q-1,if(b%p,
    P=packet(b,0,1,3);
    v=vector(2,j,shifted_value(P,p+j-1,3));
    guard(v==direct5[b]%q,"shifted parent");
    total+=v));
  print("shifted ",[(p-1)*p^4,(p-1)*p^2,total%q,vecsum(direct5)%q,naive%q]);
};
