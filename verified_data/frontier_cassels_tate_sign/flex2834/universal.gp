\\ In a fibre where one of the five Wronskians vanishes, the cofactors select that one branch.
read("geometry.gp");read("jets.gp");
sample(a0,curve,branch)={
  my(F0=subst(curve,'z,a0),d0=Mod('y,F0),pair=plane(a0,'x,d0),g=gcd(pair[1],pair[2]));
  if(poldegree(g)!=1,error("invalid projection fibre"));
  my(c0=-polcoef(g,0,'x)/polcoef(g,1,'x),W=matdet(jetAt(a0,c0,d0,4)));
  my(norm0=norm(W)*subst(branch,'z,a0)^10);
  [norm0,norm0*trace(1/W),norm0*trace(c0/W),norm0*trace(d0/W)]
};
run()={
  my(curve=eliminant('z),branch=branchOf(curve),xx=vector(42,i,i-21),rows=apply(a->sample(a,curve,branch),xx));
  my(polys=vector(4,j,polinterpolate(xx,apply(v->v[j],rows),'z)));
  print("cofactor interpolation degrees ",apply(poldegree,polys));
  for(a=22,24,if(sample(a,curve,branch)!=apply(f->subst(f,'z,a),polys),error("cofactor holdout")));
  my(f=polys[1]/content(polys[1]));
  if(pollead(f)<0,f=-f);
  if(poldegree(f)!=25||!polisirreducible(f),error("degree or irreducibility"));
  my(a=Mod('z,f),r=Mod(polys[2],f),c=Mod(polys[3],f)/r,d=Mod(polys[4],f)/r,b=bFrom(a,c,d));
  if(minors(a,b,c,d)!=[0,0,0,0,0],error("not on printed curve"));
  my(J=jetAt(a,c,d,5),J0=vecextract(J,15,31),kernel=matker(J0));
  if(matsize(kernel)!=[5,1],error("expected a single osculating hyperplane"));
  my(h=kernel[,1],coeff=J*h);
  if(coeff[1..5]!=[0,0,0,0,0]~||coeff[6]==0,error("not exactly order five"));
  h=h/h[5];
  print("minimal polynomial ",f);
  print("x2 = z; x1 = 1");
  print("x3 = ",lift(b));
  print("x4 = ",lift(c));
  print("x5 = ",lift(d));
  for(j=1,5,print("hyperplane coefficient ",j," = ",lift(h[j])));
  print("five Pfaffians zero; jet ranks through order 3,4,5: ",[matrank(J0),matrank(vecextract(J,31,31)),matrank(J)]);
  print("contact multiplicity ",5);
  print("PASS")
};
iferr(run(),err,print(err);quit(1));
quit;
