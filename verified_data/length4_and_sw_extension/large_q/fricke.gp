check()={
  my(E=ellinit([0,1,1,-2,0]),M,S,W);
  [M,S]=msfromell(E,1);W=msatkinlehner(M,389);
  if(W*S!=-S || ellrootno(E)!=1,error("Fricke eigenvalue check"));
  print("fricke ",[389,ellrootno(E),-1,matsize(W),#S])
};
iferr(check(),e,print(e);quit(1));quit
