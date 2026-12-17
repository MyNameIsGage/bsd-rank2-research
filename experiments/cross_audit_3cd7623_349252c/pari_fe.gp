default(realbitprecision,64);
read("ray.gp");
builtin()={
  my(E=ellinit([0,1,1,-4,2]),B=2600000,C=coeffs(E,3,7,B),Z=exp(2*Pi*I/49),z=Z^7);
  my(tau=sum(a=1,48,if(a%7,z^raylog(a,7)*Z^a)),W=-z^(4+1-4*6)*(tau/7)^2);
  my(h=vector(7,i,z^(i-1)/3),a=vector(B,n,sum(i=1,7,if(C[i][n],C[i][n]*h[i]))));
  my(L=lfuncreate([a,1,[0,0,1,1],2,83937^2,W]));
  print("B,FEQ bits=", [B,lfuncheckfeq(L,11/10)])
}
builtin();
