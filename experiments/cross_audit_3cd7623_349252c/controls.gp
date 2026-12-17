read("tame.gp");
\\ Evaluate the two coordinates independently through reversing the group basis.
opposite(a,r,h)={
  my(E=ellinit(a),M,f);[M,f]=msfromell(E,1);
  my(v=mtpoly(M,f,r,h),u=vector(h,i,v[(1-i)%h+1]));
  print("a,r,g,minus,plus=", [a,r,lift(znprimroot(r)),tay(v)%h,tay(u)%h])
}
opposite([0,-1,1,0,2],37,9);
opposite([0,-1,1,0,2],199,9);
opposite([1,1,0,-1154,-15345],271,9);
opposite([1,-1,0,-332311,-73733731],751,25);
print("f25=",Vecrev((1+x)^25-1)%25);
print("f9=",Vecrev((1+x)^9-1)%9);
A=ellinit([1,-1,0,-332311,-73733731]); B=ellinit([1,0,1,0,2]);
for(i=1,3,r=[3,151,271][i];print("r,a_A,a_B,card_A=", [r,ellap(A,r),ellap(B,r),ellcard(A,r)]));
print("91b1 group at 11=",ellgroup(ellinit([0,1,1,-7,5]),11));
G=0;H=0;
forvec(v=vector(4,i,[0,4]),if((v[1]*v[4]-v[2]*v[3])%5==1,G++;H+=((v[1]+v[4])%5==2)));
print("SL2(F5),trace2=", [G,H]);
