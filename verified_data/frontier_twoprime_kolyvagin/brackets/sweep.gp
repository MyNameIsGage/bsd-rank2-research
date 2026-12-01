E=ellinit([0,1,1,-2,0]);
Et=ellinit([0,-7,7,-98,-98]);
P=[0,0]; Q=[1,0]; U=[16,22]; q=5;
\\ Choose the lexicographically least affine point of exact order five.
torsgen(C,b)=
{
  my(xs=polrootsmod(elldivpol(C,q),b),pts=List());
  foreach(xs,x,foreach(ellordinate(C,x),y,listput(pts,lift([x,y]))));
  if(#pts!=q-1,error("expected a single rational 5-torsion line"));
  vecsort(Vec(pts))[1]
};
residue(C,n,T,G)=
{
  my(H=ellmul(C,T,n/q));
  for(k=0,q-1,if(ellmul(C,G,k)==H,return(k)));
  error("point outside the chosen line")
};
anchor=ellinit(Et,19);
C19=ellinit(E,19);
g19=torsgen(C19,19);
p19=residue(C19,ellcard(C19),P,g19);
q19=residue(C19,ellcard(C19),Q,g19);
u19=residue(anchor,ellcard(anchor),U,torsgen(anchor,19));
print("ell,a_ell,residual_exponent,n_plus,gp_x,gp_y,p,q,r_minus,r_plus,n_twist,gt_x,gt_y,order_u,u,determinant,pair_rank,transverse_ell,transverse_19,projective_19,projective_ell");
row(b)=
{
  my(a=ellap(E,b));
  if(a%q,return());
  my(ep=min(valuation(b+1,q),valuation(a,q)),C=ellinit(E,b),Ct=ellinit(Et,b));
  my(np=ellcard(C),nt=ellcard(Ct),G=torsgen(C,b),Gt=torsgen(Ct,b));
  if(b+1-a!=np || b+1+a!=nt,error("point counts"));
  my(p=residue(C,np,P,G),s=residue(C,np,Q,G),m=(p-s)%q,v=(p+s)%q);
  my(u=residue(Ct,nt,U,Gt),ou=ellorder(Ct,U));
  my(raw=[b,a,ep,np,G[1],G[2],p,s,m,v,nt,Gt[1],Gt[2],ou,u]);
  my(tail=if(b==19,["NA","NA","NA","NA","NA","NA"],[(p19*s-q19*p)%q,1+!!m,!!m,(m*u)%q!=0,if(m,lift(-Mod(u,q)/u19),"NA"),if(m,1,"NA")]));
  my(cols=concat(raw,tail));
  for(i=1,#cols,print1(if(i==1,"",","),cols[i]));
  print();
};
{forprime(b=2,bound,if(b%q==q-1 && kronecker(-7,b)==-1 && b!=389,row(b)));}
