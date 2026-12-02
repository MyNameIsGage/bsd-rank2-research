default(parisizemax,2000000000);
ec = ellinit([0,1,1,-2,0]);
{
foreach([5,7], q,
  my(B = ellpadicbsd(ec, q, 6), R = ellpadicregulator(ec, q, 6, [[0,0],[1,0]]));
  print("p=", q, " ellpadicbsd=", B, " Reg=", R, " ratio=", B[2]/R, " Tam(ellglobalred)=", ellglobalred(ec)[3]));
}
quit
