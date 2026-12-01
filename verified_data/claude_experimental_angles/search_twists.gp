/* Quadratic-twist search for analytic-rank-2 curves with nontrivial Sha_an.
   Twist E by fundamental discriminant d, |d|<=DMAX, conductor <= NMAX. Sha_an as in calib.gp. */
default(parisize,10^9); default(parisizemax,4*10^9); default(realprecision,38);
twsrch(base,tag,dlo,dhi,NMAX,TL,fn)={
  my(t0=getabstime(),cnt=0,E,N,ar,g,R,s,k);
  for(ad=dlo,dhi, if(getabstime()-t0>TL,break);
   foreach([ad,-ad],d, if(!isfundamental(d)||d==1,next);
    E=ellminimalmodel(ellinit(elltwist(base,d))); k=E[1..5];
    N=ellglobalred(E)[1]; if(N>NMAX,next);
    if(ellrootno(E)!=1,next);
    ar=ellanalyticrank(E); if(ar[1]!=2,next);
    g=ellrank(E,2); if(g[1]<2, write(fn,Str(tag,";",d,";",k,";",N,";NA;",ar[2]/2/ellbsd(E),";nogens")); next);
    g=ellsaturation(E,g[4],100);
    R=matdet(ellheightmatrix(E,g[1..2]));
    s=ar[2]/2/(ellbsd(E)*R); cnt++;
    write(fn, Str(tag,";",d,";",k,";",N,";",round(s),";",s,";",g[1..2]))));
  cnt};
