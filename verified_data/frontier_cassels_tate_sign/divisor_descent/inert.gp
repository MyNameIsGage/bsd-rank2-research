inert(F)={
  my(R=List());
  forprime(p=7,10000,
    if(2834%p==0 || prod(i=1,2,F[4][i][1]*F[5][i][1])%p==0,next);
    my(f=Polrev(F[1],'z)*Mod(1,p));if(!polisirreducible(f),next);
    my(aa=polrootsmod(Polrev(F[2]),p),bb=polrootsmod(Polrev(F[3]),p));if(#aa!=5 || #bb!=4,next);
    my(a=aa[1],b=bb[1],frame=inertFrame(F,p,f,a,b));if(!#frame,next);
    my(P=descendedChar(frame[4],p));
    my(fa=factormod(P,p));listput(R,[p,lift([a,b]),lift(Vec(P)),vector(matsize(fa)[1],i,[poldegree(fa[i,1]),fa[i,2]])]);
    if(matsize(fa)[1]==1 || #R==15,break));
  Vec(R)
};

imageWitness(F)={
  my(E=ellminimalmodel(ellinit([1,-1,1,-8109,-279017])),D=E.disc,B=factor(abs(D)),I=[],J=[]);
  for(i=1,matsize(B)[1],my(l=B[i,1],v=B[i,2]);if(l!=5 && E.c4%l && v%5,I=[l,v];break));
  forprime(l=2,50,if(D%l && l!=5,my(t=ellap(E,l),d=lift(Mod(t^2-4*l,5)));if(kronecker(d,5)==-1,J=[l,t,d];break)));
  if(!#I || !#J,error("missing image witness"));[E[1..5],E.c4,D,I,J];
};
