\\ Rational generator order and all signs in the local rows are fixed below.
E=ellinit([1,-1,0,-672055191,-6705708066275]);
F=ellinit([1,-1,0,234,256]);
pts=[[2,26],[-1,5],[29,161]];
auxlist=[11,31,131];
q=5;
print("PARI ",version());
print("TRIPLE ",auxlist);
print("F_GENERATORS ",pts," ON_CURVE ",apply(P->ellisoncurve(F,P),pts));
for(i=1,2,my(C=[E,F][i],r=ellglobalred(C)); print(["E","F"][i]," conductor=",r[1]," disc=",factor(C.disc)," tamagawa=",r[3]," bad [p,kod,c]=",vector(matsize(r[4])[1],j,[r[4][j,1],r[5][j][2],r[5][j][4]])," a5=",ellap(C,5)));
localData(C,points,l,show)={
  my(G=ellinit(C,l), N=ellcard(G), ord=valuation(N,q), cyc=G.cyc,H=G.gen[1],h=N/q^ord);
  if(l%q!=1 || !ord || (#cyc>1 && cyc[2]%q==0), return([]));
  my(T=ellmul(G,H,N/q),g=lift(znprimroot(l)),z=Mod(g,l)^((l-1)/q), base=ellmul(G,H,h));
  my(row=apply(P->elllog(G,ellmul(G,P,h),base,q^ord)%q,points));
  my(t=elltatepairing(G,T,H,q)^((l-1)/q),b=znlog(t,z,q));
  if(t^q!=1 || t==1,error("degenerate pairing"));
  if(show,print("F [ell, #,cyc,H,g, reducedTate, b, row] ",[l,N,cyc,lift(H),g,lift(t),b,row]));
  [b,row]
};
L=apply(l->localData(F,pts,l,1),auxlist);
A=matrix(3,3,i,j,L[i][2][j]);
pB=prod(i=1,3,L[i][1])%q;
detA=matdet(A)%q;
V=(pB*detA^2)%q;
print("F [det,product of weights,weighted determinant] ", [detA,pB,V]);
if(V==0,error("singular witness"));
print("E ratio for d=1,2,3,4 ",vector(4,d,lift(Mod(2,q)/(d^3*V))));
sturm=floor(196794*prod(i=1,4,1+1/[2,3,13,29][i])/6);
print("STURM bound=",sturm," mismatches=",#select(x->x%5!=0,ellan(E,sturm)-ellan(F,sturm)));
forprime(l=5,50,if(196794%l!=0 && kronecker(ellap(E,l)^2-4*l,5)==-1,print("IRREDUCIBLE Frobenius [l,a] ",[l,ellap(E,l)]);break));
print("F/E at optional prime 41 ",[ellcard(ellinit(F,41)),ellcard(ellinit(E,41))]);



Pbase=[-14967,7490];
print("E_GENERATOR ",Pbase," ON_CURVE ",ellisoncurve(E,Pbase));
candidates=vector(124,i,vector(3,j,(i\5^(j-1))%5));
scanMordellWeil(lo,hi,cands)={
  my(used=0, usable=0, before=0);
  forprime(l=lo,hi,
    if(196794%l==0 || l%5!=1,next);
    my(frow=localData(F,pts,l,0),erow=localData(E,[Pbase],l,0));
    if(#frow==0 || #erow==0,next);
    used++;
    before=#cands;
    cands=select(v->(erow[1]*erow[2][1]^2 - 2*frow[1]*(frow[2]*v~)^2)%5==0,cands);
    if(#cands<before, print("MW FILTER [l,E [b,row],F [b,row],number left] ",[l,erow,frow,#cands]));
  );
  print("MW FILTER [from,to,admissible,survivors] ",[lo,hi,used,cands]);
  cands
};
survivors=scanMordellWeil(2,1000,candidates);
confirmed=scanMordellWeil(1001,3000,survivors);
if(#confirmed!=2,error("expected one vector up to sign"));
if(confirmed != [[2,1,1],[3,4,4]],error("unexpected MW preimages"));
if([detA,pB,V] != [1,1,1],error("unexpected witness"));
print("ADAPTED BASIS columns [MW,Q1,Q2], determinant=",matdet([2,1,0;1,0,1;1,0,0])%5);
quit;
