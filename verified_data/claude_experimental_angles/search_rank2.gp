/* Random search for rank-2 curves with small coefficients, any conductor <= NMAX.
   Output: ainvs(minimal), N, Sha_an. Sha_an = L''(1)/2 / (ellbsd*Reg), Reg from ellrank points saturated to 100. */
default(parisize,10^9); default(parisizemax,4*10^9); default(realprecision,38);
srch(seed,B,NMAX,TL,fn)={
  my(t0=getabstime(),seen=Map(),cnt=0,E,a,N,ar,g,R,s,k);
  setrand(seed);
  while(getabstime()-t0<TL,
    a=[random(2),random(3)-1,random(2),random(2*B+1)-B,random(2*B+1)-B];
    iferr(E=ellinit(a),err,next); if(E==[]||E.disc==0,next);
    E=ellminimalmodel(E); k=E[1..5];
    if(mapisdefined(seen,k),next); mapput(seen,k,1);
    N=ellglobalred(E)[1]; if(N>NMAX,next);
    if(ellrootno(E)!=1,next);
    g=ellrank(E,1); if(g[1]<2,next);
    ar=ellanalyticrank(E); if(ar[1]!=2,next);
    g=ellsaturation(E,g[4],100); if(#g<2,next);
    R=matdet(ellheightmatrix(E,g[1..2]));
    s=ar[2]/2/(ellbsd(E)*R); cnt++;
    write(fn, Str(k,";",N,";",round(s),";",s,";",g[1..2])));
  cnt};
