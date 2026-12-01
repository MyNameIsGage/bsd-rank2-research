testField(d,q) = {
  my(F=ellinit(elltwist(E,d)),r=ellrank(F), pts=r[4],T=ellsaturation(F,pts,20)[1]);
  my(info=ellglobalred(F),N=info[1],aq=ellap(F,q),t=elltors(F)[1]);
  print("twist ", [d,q,N,kronecker(d,389),kronecker(d,q),aq,r[1..2],t,info[3],T]);
  if(kronecker(d,389)!=1 || gcd(q,d*N*t*info[3])!=1 || aq%q==0,error("ordinary hypotheses"));
  my(v=ellpadiclambdamu(E,q,d)); print("lambda_mu ",v);
  if(v!=[1,0],return());
  my(first=[],firstEll=0);
  forprime(ell=3,200000,
    if(ell==389 || ell==q || (ell+1)%q || kronecker(d,ell)!=-1,next);
    my(a=ellap(E,ell)); if(a%q,next);
    my(C=ellinit(E,ell),CT=ellinit(F,ell),N1=ellcard(C),N2=ellcard(CT));
    if(N1!=ell+1-a || N2!=ell+1+a,error("local orders"));
    my(c1=ellgroup(C),c2=ellgroup(CT));
    if((#c1>1 && c1[2]%q==0) || (#c2>1 && c2[2]%q==0),error("local q-rank"));
    my(u=reducept(CT,T,ell),ordU=ellorder(CT,u),red=ellmul(CT,u,N2/q));
    if(red==[0],next);
    my(vec=covector(C,N1,ell,q));if(vec==[0,0],next);
    my(det=if(#first,lift(Mod(first[1]*vec[2]-first[2]*vec[1],q)),0));
    if(#first && !det,next);
    print("support ",[ell,a,valuation(gcd(ell+1,a),q),vec,N2,ordU,lift(red)]);
    if(#first, print("pair ",[firstEll,ell,det]);return());
    first=vec;firstEll=ell
  );
  error("no independent pair by 200000");
}
