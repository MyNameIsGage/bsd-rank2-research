\\ Four global Selmer classes locally evaluated on a rational flex in the short model.
\\ The archived GP file contains only the two explicit polynomial assignments.
f=y^8-4*y^7+7*y^6-7*y^5+1693*y^4-3379*y^3+6040*y^2-4351*y-236639;
read("../../nontrivial_sha/q3/explicit_elements.gp");
Es=ellinit([0,0,0,1501,2078]); E=ellinit([1,-1,0,94,9]); f3=elldivpol(Es,3);
check(x,m)=if(!x,error(m));
classlog(t,p,z)={
  my(v=valuation(t,p));check(padicprec(t,p)>v && v%3==0,"unexpected cubic valuation or insufficient precision");
  my(u=Mod(lift(t/p^v),p)^((p-1)/3));
  if(u==1,return(0)); if(u==z,return(1));check(u==z^2,"not a cubic character");2
};
flexdata(X,Y,p,z)={
  my(w=(3*X^2+1501)/(2*Y),u=(1+w)/2);
  check(valuation(subst(f,y,u),p)>=10,"flex field relation");
  my(FP=24-Y-w*(-1-X), FQ=280-Y-w*(31-X));
  my(a=[FP,FQ,subst(lift(A1),y,u),subst(lift(A2),y,u)]);
  [lift(Mod(lift(u),p)), lift(Mod(lift(Y),p)),vector(4,j,classlog(a[j],p,z)),vector(4,j,valuation(a[j],p))]
};
record(p,n)={
  my(G=ellgroup(E,p));check(p%3==1&&G[1]%3==0&&(#G==1||G[2]%3!=0),"not unipotent");
  my(xs=polrootspadic(f3,p,n));check(#xs==1,"nonunipotent x roots");my(X=xs[1],Y=sqrt(X^3+1501*X+2078));
  my(z=vecmin(lift(polrootsmod(x^2+x+1,p))),s1=flexdata(X,Y,p,z),s2=flexdata(X,-Y,p,z));
  if(s1[1]>s2[1] || (s1[1]==s2[1] && s1[2]>s2[2]),my(tmp=s1);s1=s2;s2=tmp);
  for(j=1,4,check((s1[3][j]+s2[3][j])%3==0,"opposite flex classes"));
  [p,G,z,lift(Mod(lift(X),p)),s1,s2]
};
work()={
 my(pr=eval(getenv("KURI_FLEX_PRIMES")),rows=matrix(#pr,4));
 for(i=1,#pr,my(d=record(pr[i],24));check(d==record(pr[i],43),"p-adic precision mismatch");
   print("row ",d); rows[i,]=d[5][3]);
 my(pos13=setsearch(pr,13),pos31=setsearch(pr,31));check(pos13&&pos31,"missing anchor");
 my(A=matrix(2,4,i,j,rows[if(i==1,pos13,pos31),j]));my(S=[0,2;0,0;1,0;0,1]);check(lift(Mod(A,3)*S)==matrix(2,2),"strict representatives");
 check(matrank(Mod(A[,1..2],3))==2 && matrank(Mod(S,3))==2,"anchor and kernel ranks");
 print("strict ",[Vec(A[1,]),Vec(A[2,]),Vec(S[,1]),Vec(S[,2]),matrank(Mod(A,3))]);
 print("allrank ",matrank(Mod(rows,3)));
 for(i=1,#pr-3,for(j=i+1,#pr-2,for(k=j+1,#pr-1,for(l=k+1,#pr,
   my(sel=[i,j,k,l],B=matrix(4,4,ii,jj,rows[sel[ii],jj]),d=lift(Mod(matdet(B),3)));
   print("quad ",[pr[i]*pr[j]*pr[k]*pr[l],pr[i],pr[j],pr[k],pr[l],d])))));
 print("done ",#pr);
};
work();
quit
