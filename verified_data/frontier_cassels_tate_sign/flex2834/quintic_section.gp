read("geometry.gp");read("payload.gp");
monomials()={
  my(L=List());
  for(n=0,5,for(a=0,n,for(b=0,n-a,for(c=0,n-a-b,listput(L,[a,b,c,n-a-b-c])))));
  Vec(L)
};
evaluateMon(X,e)=prod(i=1,4,X[i+1]^e[i]);
getFibre(a,planePoly)={
  my(d=Mod('y,subst(planePoly,'z,a)),eq=plane(a,'x,d),lin=gcd(eq[1],eq[2]));
  if(poldegree(lin)!=1,error("projection fibre degeneracy"));
  my(c=-polcoef(lin,0,'x)/polcoef(lin,1,'x));
  [1,a,bFrom(a,c,d),c,d]
};
pickBasis(curve)={
  my(p=246641,e=monomials(),pts=vector(7,i,getFibre(Mod(i-3,p),curve)),n=#e,M=matrix(35,n));
  for(i=1,7,for(j=1,n,
    my(cur=lift(evaluateMon(pts[i],e[j])));
    for(k=0,4,M[5*i-4+k,j]=polcoef(cur,k,'y))
  ));
  my(ind=matindexrank(M)[2]);
  if(#ind!=25,error("degree-five coordinate ring rank"));
  vector(25,i,e[ind[i]])
};
run()={
  my(v=payload(),f=v[1],pts=v[2],e=pickBasis(eliminant('z)));
  print("building exact characteristic-zero evaluation on 25 independent sections");
  my(vals=apply(ex->lift(evaluateMon(pts,ex)),e));
  my(M=matrix(25,25,i,j,polcoef(vals[j],i-1,'z)),kh=matker(M));
  if(matsize(kh)!=[25,1],error("extra section vanishes on the flexes"));
  my(u=kh[,1]);u=u/content(u);
  if(sum(j=1,25,u[j]*vals[j])!=0,error("flex evaluation"));
  print("nonzero quintic monomial exponents [x2,x3,x4,x5] and coefficients, x1 fills to degree 5");
  for(j=1,25,if(u[j],print([e[j],u[j]])));
  print("PASS")
};
iferr(run(),err,print(err);quit(1));
quit;
