splitcheck(id,a,p,V)={
  my(E=ellinit(a),A=ellinit(a,O(p^17)),U=A.tate[1],q=A.tate[3],v=valuation(q,p));
  if(ellap(E,p)!=1 || v!=valuation(E.disc,p) || A.tate[2]^2!=U,error("Tate data"));
  my(H=ellpadicheightmatrix(E,p,12,V),R=ellpadicregulator(E,p,12,V));
  my(delta=matdet(H[1]+H[2])-matdet(H[1])-matdet(H[2]),sol=(R-matdet(H[1]))/delta);
  my(E2=1-24*sum(j=1,17,sigma(j)*q^j),s=1/(U*log(q))+(E2-U*E.b2)/(12*U));
  my(old=s+(v-1)/(U*log(q)),L=log(q)/v,lg=log(1+p+O(p^18)));
  print("id,p,ord,ap,ord(det H2)=", [id,p,v,ellap(E,p),valuation(matdet(H[2]),p)]);
  print("u2,q=", [U,q]);print("s,sol=", [s,sol]);
  print("v(s-sol,s+sol,old-sol,Rplus-R,Rminus-R)=", [valuation(s-sol,p),valuation(s+sol,p),valuation(old-sol,p),valuation(matdet(H[1]+s*H[2])-R,p),valuation(matdet(H[1]-s*H[2])-R,p)]);
  print("L*R/log^3=",L*R/lg^3," residue=",lift(L*R/lg^3)%p^2)
}
splitcheck("433a1",[1,0,0,0,1],433,[[-1,1],[0,1]]);
splitcheck("1615a1",[1,0,0,-215,1192],5,[[9,-2],[-1,38]]);
splitcheck("1141a1",[1,0,0,-27,94],7,[[9,20],[23,97]]);
