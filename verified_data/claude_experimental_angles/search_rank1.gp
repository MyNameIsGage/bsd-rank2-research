/* Random search for rank-1 curves; Sha_an = L'(1) / (ellbsd*Reg), Reg from ellrank points saturated to 100.
   Keeps every curve with Sha_an>1 and a 1-in-20 sample of Sha_an=1 curves (controls). */
default(parisize,10^9); default(parisizemax,4*10^9); default(realprecision,38);
srch1(seed,B,NMAX,TL,fn)={
  my(t0=getabstime(),seen=Map(),cnt=0,E,a,N,ar,g,R,s,k);
  setrand(seed);
  while(getabstime()-t0<TL,
    a=[random(2),random(3)-1,random(2),random(2*B+1)-B,random(2*B+1)-B];
    iferr(E=ellinit(a),err,next); if(E==[]||E.disc==0,next);
    E=ellminimalmodel(E); k=E[1..5];
    if(mapisdefined(seen,k),next); mapput(seen,k,1);
    N=ellglobalred(E)[1]; if(N>NMAX,next);
    if(ellrootno(E)!=-1,next);
    ar=ellanalyticrank(E); if(ar[1]!=1,next);
    g=ellrank(E,1); if(g[1]<1,next);
    g=ellsaturation(E,g[4],100); if(#g<1,next);
    R=ellheight(E,g[1]);
    s=ar[2]/(ellbsd(E)*R); cnt++;
    if(round(s)>1 || random(20)==0, write(fn, Str(k,";",N,";",round(s),";",s,";",g[1]))));
  cnt};
