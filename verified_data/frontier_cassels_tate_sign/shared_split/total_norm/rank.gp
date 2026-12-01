rankCertificate(rs)={
  my(V=Mod(1,5)*Mat(apply(t->t~,rs))~,n=matsize(V)[2],M=vecextract(V,[1..#rs],[1..n-1]),r=matrank(M),a=matrank(V));
  if(a==r,
    my(co=matinverseimage(M,V[,n]));if(M*co!=V[,n],error("column solution"));
    return([r,a,0,Vec(lift(co))])
  );
  my(ix=Vec(matindexrank(V)[1]),P=vecextract(V,ix,[1..n]),t=vector(n,i,i==n)~,c=matinverseimage(P~,Mod(1,5)*t));
  if(P~*c!=t,error("dual obstruction"));[r,a,ix,Vec(lift(c))]
};
