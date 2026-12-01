\\ Polynomial identities over Q, with a final reduction for the local coordinate changes.
run() = {
  my(V=[1,0,2;2,1,1;0,2,1],w=[2,1,3],X=['x,'y,'z],M=V~*matdiagonal(vector(3,i,w[i]*X[i]))*V);
  my(d=matdet(V)^2*prod(i=1,3,w[i]),P=matdet(M));
  if(P!=d*prod(i=1,3,X[i]),error("tame determinant"));
  my(change=[1,2,0;0,1,0;0,0,2]);
  if(matdet(change~*M*change)!=matdet(change)^2*P,error("global basis covariance"));
  if(substvec(P,X,-X)!=-P,error("three inverse ray generators"));
  print("tame: det(V), integer mixed coefficient, changed coefficient ",[matdet(V),d,matdet(change)^2*d]);
  my(J=[0,1;-1,0],C=matrix(6,6));
  C[3,4]=5*2;C[4,3]=-C[3,4];C[5,6]=25*3;C[6,5]=-C[5,6];
  my(v=[1,1,2,3,4,1],H=matid(6)+v~*v,K=matrix(6,6,i,j,i-j),A=C+'t*H+'t^2*K);
  my(F=matdet(A),L=6,vol=matdet(2*J)*matdet(3*J),R=matdet(H[1..2,1..2]));
  if(polcoef(F,0)||polcoef(F,1)||polcoef(F,2)!=5^L*vol*R,error("divided vertical coefficient"));
  if(Mod(polcoef(F,6),5)!=Mod(matdet(H),5),error("first possible residual coefficient"));
  my(W=2*J, U=[2,1;1,1]);
  my(block=25*W, B=block/25, pullback=5*B~*block^-1*B);
  if(5*pullback!=-W,error("second layer pullback at exponent 25"));
  if(U~*W*U!=matdet(U)*W,error("alternating plane change"));
  print("vertical: q^L, graded determinant product, free regulator, [t^2]/q^L, [t^6] mod 5 ",[5^L,vol,R,polcoef(F,2)/5^L,polcoef(F,6)%5]);
  print("constant exponent-25 plane, pulled back and identified via numerator mod 5 ",lift(Mod(5*pullback,5)));
  my(q=5, raw=Mod(4,5)/1, euler=(1-1/Mod(2,5))^2, volumes=[1,4], kappa=[1,4]);
  my(units=vector(2,i,(kappa[i]*volumes[i])%q),bsd=[(-1)^2*1%q,(-1)^3*4%q]);
  if(units!=bsd || raw/euler!=1,error("signed unit normalization"));
  print("2834 vertical and Euler-normalized multipliers; both marked kappa*V ",[lift(raw),lift(raw/euler),units]);
  print("PASS");
};
iferr(run(),err,print(err);quit(1));
quit;
